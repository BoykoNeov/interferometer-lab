"""Check that index.html is src/ui.html with a WASM module embedded."""
import base64
import pathlib
import sys

root = pathlib.Path(__file__).resolve().parent.parent
ui = (root / "src/ui.html").read_text(encoding="utf-8")
page = (root / "index.html").read_text(encoding="utf-8")
head, tail = ui.split("__WASM_B64__")
if not (page.startswith(head) and page.endswith(tail)):
    sys.exit("index.html does not match src/ui.html: run ./build-wasm.sh and commit the result")
wasm = base64.b64decode(page[len(head):len(page) - len(tail)], validate=True)
if not wasm.startswith(b"\0asm"):
    sys.exit("index.html does not contain a WASM module: run ./build-wasm.sh")
print(f"index.html matches src/ui.html ({len(wasm) // 1024} KB wasm)")
