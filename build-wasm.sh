#!/usr/bin/env bash
# Build the WASM core and embed it (base64) into the single-file browser app.
# Writes index.html, the published page.
set -euo pipefail
cd "$(dirname "$0")"
export PATH="$HOME/.cargo/bin:$PATH"
RUSTFLAGS="-C target-feature=+simd128" \
  cargo build --release --lib --target wasm32-unknown-unknown
WASM="${CARGO_TARGET_DIR:-target}/wasm32-unknown-unknown/release/interferometer.wasm" python3 - <<'PY'
import base64, os, pathlib
wasm = pathlib.Path(os.environ["WASM"]).read_bytes()
html = pathlib.Path("src/ui.html").read_text(encoding="utf-8")
assert html.count('"__WASM_B64__"') == 1
out = html.replace("__WASM_B64__", base64.b64encode(wasm).decode())
pathlib.Path("index.html").write_text(out, encoding="utf-8")
print(f"index.html written ({len(out)//1024} KB, wasm {len(wasm)//1024} KB)")
PY
