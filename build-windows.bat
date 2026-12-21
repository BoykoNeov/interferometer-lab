@echo off
rem Build interf.exe + interf-gui.exe (requires Rust from https://rustup.rs)
cargo build --release
copy /Y target\release\interf.exe interf.exe
copy /Y target\release\interf-gui.exe interf-gui.exe
echo Done: interf.exe, interf-gui.exe
