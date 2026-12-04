"""A PDF page as an image, or as its drawing commands. SPEC_24 section 3.

Ghostscript does both, so nothing else is needed. For the drawing commands the page is rewritten with its
content uncompressed (`pdfwrite`), and the path operators of the content stream are read here: every path
painted, with its points in page units (1/72 inch, origin bottom left, before any page rotation), its stroke
and fill colors as the file gives them, its line width and its dash pattern.

What is read: `m l c v y re h`, the painting operators, `q Q cm`, `w d`, the color operators, and form
XObjects (`Do`), which are entered with their own matrix. A curve segment contributes its end point only, so a
path made of curves is known by its end points; that is enough for markers and for polylines, and a figure whose
curves are Beziers is not read finer than its nodes. Text and images are skipped.
"""

from __future__ import annotations

import re
import shutil
import subprocess
import tempfile
import zlib
from dataclasses import dataclass
from pathlib import Path

import numpy as np


def find_ghostscript(given=None) -> str:
    for name in ([given] if given else ["gswin64c", "gswin32c", "gs"]):
        found = shutil.which(name)
        if found:
            return found
    raise FileNotFoundError("Ghostscript is needed to read the PDF and none was found.")


def render(pdf, page, dpi, device="pnggray", gs=None, switches=()) -> np.ndarray:
    """Page `page` (from 1) at `dpi`, as the image array Ghostscript's `device` gives (`pnggray`: gray, 0 to
    255; `png16m`: RGB). `switches` are passed through, for example `-dFILTERVECTOR` to draw the images only."""
    from PIL import Image

    with tempfile.TemporaryDirectory() as directory:
        out = Path(directory) / "page.png"
        subprocess.run([find_ghostscript(gs), "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", f"-sDEVICE={device}",
                        f"-r{dpi}", f"-dFirstPage={page}", f"-dLastPage={page}", *switches,
                        f"-sOutputFile={out}", str(pdf)], check=True)
        with Image.open(out) as image:
            return np.asarray(image.convert("L" if device == "pnggray" else "RGB"))


@dataclass(frozen=True)
class PaintedPath:
    """One painted path. `subpaths` are arrays (n, 2) of page x, y."""
    operator: str        #: S, s, f, F, f*, B, B*, b, b*
    subpaths: tuple
    stroke: tuple        #: the stroke color's components as written (1, 3 or 4 numbers)
    fill: tuple
    width: float         #: the line width in page units
    dash: tuple          #: the dash array in page units, empty for a solid line
    order: int           #: its place in the drawing order

    @property
    def stroked(self):
        return self.operator in ("S", "s", "B", "B*", "b", "b*")

    @property
    def filled(self):
        return self.operator in ("f", "F", "f*", "B", "B*", "b", "b*")

    @property
    def points(self):
        return np.vstack(self.subpaths)

    @property
    def low(self):
        return self.points.min(axis=0)

    @property
    def high(self):
        return self.points.max(axis=0)

    @property
    def center(self):
        return 0.5 * (self.low + self.high)


_OBJECT = re.compile(rb"(\d+) (\d+) obj(.*?)endobj", re.S)
_TOKEN = re.compile(r"\[[^\]]*\]|\((?:\\.|[^\\)])*\)|<<|>>|<[0-9A-Fa-f\s]*>|/[^\s/\[\]()<>]*|"
                    r"[-+]?(?:\d+\.?\d*|\.\d+)|[A-Za-z'\"*]+")
_PAINT = ("S", "s", "f", "F", "f*", "B", "B*", "b", "b*", "n")
_STROKE_COLOR = ("G", "RG", "K", "SC", "SCN")
_FILL_COLOR = ("g", "rg", "k", "sc", "scn")


def _stream(body):
    i = body.find(b"stream")
    if i < 0:
        return body, None
    data = body[i + 6:]
    data = data[2:] if data[:2] == b"\r\n" else data[1:]
    data = data[:data.rfind(b"endstream")]
    header = body[:i]
    if b"FlateDecode" in header:
        data = zlib.decompressobj().decompress(data)
    return header, data


def _objects(raw):
    out = {int(m.group(1)): m.group(3) for m in _OBJECT.finditer(raw)}
    for number, body in list(out.items()):
        header, data = _stream(body)
        if data is None or b"/ObjStm" not in header:
            continue
        count = int(re.search(rb"/N (\d+)", header).group(1))
        first = int(re.search(rb"/First (\d+)", header).group(1))
        index = list(map(int, data[:first].split()))
        for k in range(count):
            end = index[2 * k + 3] if k + 1 < count else len(data) - first
            out[index[2 * k]] = data[first + index[2 * k + 1]:first + end]
    return out


def _multiply(a, b):
    """The matrix `a` followed by `b`, each as PDF's six numbers."""
    return (a[0] * b[0] + a[1] * b[2], a[0] * b[1] + a[1] * b[3], a[2] * b[0] + a[3] * b[2],
            a[2] * b[1] + a[3] * b[3], a[4] * b[0] + a[5] * b[2] + b[4], a[4] * b[1] + a[5] * b[3] + b[5])


def _numbers(tokens):
    out = []
    for token in tokens:
        try:
            out.append(float(token))
        except ValueError:
            pass
    return out


class _Reader:
    def __init__(self, objects):
        self.objects = objects
        self.out = []

    def _resolve(self, body, name):
        """The dictionary entry `name` of `body`, following one indirect reference."""
        m = re.search(rb"/" + name + rb"\s*(\d+) 0 R", body)
        if m:
            return self.objects[int(m.group(1))]
        m = re.search(rb"/" + name + rb"\s*<<(.*?)>>", body, re.S)
        return m.group(1) if m else b""

    def forms(self, body):
        resources = self._resolve(body, b"Resources")
        xobjects = self._resolve(resources, b"XObject")
        return {m.group(1).decode(): int(m.group(2)) for m in re.finditer(rb"/(\S+?)\s+(\d+) 0 R", xobjects)}

    def run(self, content, matrix, forms, state=None, depth=0):
        state = dict(state or {"width": 1.0, "dash": (), "stroke": (0.0,), "fill": (0.0,)})
        stack, operands, path, current = [], [], [], None
        in_text = False
        for token in _TOKEN.findall(content.decode("latin1")):
            first = token[0]
            if first in "[(</" or first.isdigit() or first in "+-.":
                operands.append(token)
                continue
            a, operands = operands, []
            if token == "BT":
                in_text = True
            elif token == "ET":
                in_text = False
            elif in_text:
                if token in _FILL_COLOR:
                    state["fill"] = tuple(_numbers(a))
                continue
            elif token == "q":
                stack.append((matrix, dict(state)))
            elif token == "Q":
                if stack:
                    matrix, state = stack.pop()
            elif token == "cm":
                matrix = _multiply(tuple(_numbers(a)[-6:]), matrix)
            elif token == "w":
                state["width"] = _numbers(a)[-1]
            elif token == "d":
                state["dash"] = tuple(_numbers(re.findall(r"[-+.\d]+", a[0]))) if a else ()
            elif token in _STROKE_COLOR:
                state["stroke"] = tuple(_numbers(a))
            elif token in _FILL_COLOR:
                state["fill"] = tuple(_numbers(a))
            elif token in ("m", "l", "c", "v", "y"):
                x, y = _numbers(a)[-2:]
                point = (matrix[0] * x + matrix[2] * y + matrix[4], matrix[1] * x + matrix[3] * y + matrix[5])
                if token == "m" or current is None:
                    current = [point]
                    path.append(current)
                else:
                    current.append(point)
            elif token == "re":
                x, y, w, h = _numbers(a)[-4:]
                corners = [(x, y), (x + w, y), (x + w, y + h), (x, y + h)]
                current = [(matrix[0] * u + matrix[2] * v + matrix[4], matrix[1] * u + matrix[3] * v + matrix[5])
                           for u, v in corners]
                path.append(current)
                current = None
            elif token == "h":
                if current:
                    current.append(current[0])
                current = None
            elif token in _PAINT:
                if path and token != "n":
                    scale = float(np.sqrt(abs(matrix[0] * matrix[3] - matrix[1] * matrix[2])))
                    self.out.append(PaintedPath(token, tuple(np.array(s, dtype="float64") for s in path),
                                                state["stroke"], state["fill"], state["width"] * scale,
                                                tuple(d * scale for d in state["dash"]), len(self.out)))
                path, current = [], None
            elif token == "Do" and a and depth < 8:
                number = forms.get(a[-1].lstrip("/"))
                if number is None:
                    continue
                header, data = _stream(self.objects[number])
                if data is None or b"/Form" not in header:
                    continue
                m = re.search(rb"/Matrix\s*\[([^\]]*)\]", header)
                inner = _multiply(tuple(_numbers(m.group(1).decode().split())), matrix) if m else matrix
                self.run(data, inner, self.forms(header) or forms, state, depth + 1)
        return self.out


def painted_paths(pdf, page, gs=None) -> list:
    """Every path painted on page `page` (from 1), in drawing order (module docstring)."""
    with tempfile.TemporaryDirectory() as directory:
        out = Path(directory) / "page.pdf"
        subprocess.run([find_ghostscript(gs), "-q", "-dSAFER", "-dBATCH", "-dNOPAUSE", "-sDEVICE=pdfwrite",
                        "-dCompressPages=false", "-dCompressFonts=false", f"-dFirstPage={page}",
                        f"-dLastPage={page}", f"-sOutputFile={out}", str(pdf)], check=True)
        raw = out.read_bytes()
    objects = _objects(raw)
    pages = [body for body in objects.values()
             if re.search(rb"/Type\s*/Page\b", body) and b"/Contents" in body]
    if len(pages) != 1:
        raise ValueError(f"{pdf} page {page}: found {len(pages)} page objects in the rewritten file")
    body = pages[0]
    reader = _Reader(objects)
    numbers = re.search(rb"/Contents\s*(\[[^\]]*\]|\d+ 0 R)", body).group(1)
    content = b"\n".join(_stream(objects[int(n)])[1] for n in re.findall(rb"(\d+) 0 R", numbers))
    return reader.run(content, (1.0, 0.0, 0.0, 1.0, 0.0, 0.0), reader.forms(body))


def embedded_image(pdf, width, height) -> np.ndarray:
    """The one image of `width` by `height` pixels stored in the file as JPEG, decoded as stored: RGB, with no
    resampling. For a figure that is a picture, read in its own pixels."""
    import io

    from PIL import Image

    raw = Path(pdf).read_bytes()
    found = []
    for match in _OBJECT.finditer(raw):
        body = match.group(3)
        i = body.find(b"stream")
        header = body[:i] if i >= 0 else b""
        if (b"/Image" in header and b"DCTDecode" in header
                and re.search(rb"/Width\s+%d\b" % width, header) and re.search(rb"/Height\s+%d\b" % height, header)):
            data = body[i + 6:]
            data = data[2:] if data[:2] == b"\r\n" else data[1:]
            found.append(data[:data.rfind(b"endstream")])
    if len(found) != 1:
        raise ValueError(f"{pdf}: {len(found)} JPEG images of {width} by {height}; one is expected")
    with Image.open(io.BytesIO(found[0])) as image:
        return np.asarray(image.convert("RGB"))
