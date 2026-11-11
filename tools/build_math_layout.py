"""Build only the isolated math layout library, optionally its browser module.

Usage: python tools/build_math_layout.py [--emcc /path/to/em++]
Does not rebuild, install, or replace the symbolic _core extension.
"""
import argparse
from pathlib import Path
import shutil
import subprocess
import sys

root = Path(__file__).resolve().parents[1]
src = root / "cpp/math_layout"
dest = root / "python/wolfsymb"
p = argparse.ArgumentParser()
p.add_argument("--emcc", help="Path to Emscripten em++ (optional browser build)")
args = p.parse_args()
suffix = ".dylib" if sys.platform == "darwin" else ".dll" if sys.platform == "win32" else ".so"
subprocess.run([shutil.which("clang++") or "c++", "-std=c++17", "-O2", "-shared",
                "-fPIC", str(src / "line_breaker.cpp"), str(src / "bridge.cpp"),
                "-o", str(dest / ("_math_layout" + suffix))], check=True)
if args.emcc:
    assets = dest / "math_layout_assets"
    assets.mkdir(exist_ok=True)
    subprocess.run([args.emcc, "-std=c++17", "-Oz", "-fexceptions",
        str(src / "line_breaker.cpp"), str(src / "bridge.cpp"),
        "-sDISABLE_EXCEPTION_CATCHING=0", "-sMODULARIZE=1", "-sEXPORT_ES6=1",
        "-sENVIRONMENT=worker", "-sSINGLE_FILE=1", "-sALLOW_MEMORY_GROWTH=1",
        "-sWASM_ASYNC_COMPILATION=0", "-sFILESYSTEM=0",
        '-sEXPORTED_FUNCTIONS=["_wolfsymb_layout","_wolfsymb_layout_free","_malloc","_free"]',
        '-sEXPORTED_RUNTIME_METHODS=["UTF8ToString","stringToNewUTF8"]',
        "-o", str(assets / "line_breaker.mjs")], check=True)
    shutil.copyfile(src / "THIRD_PARTY.md", assets / "THIRD_PARTY.md")
