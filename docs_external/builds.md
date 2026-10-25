# Build locations

Keep local build output under the ignored `.build/` location. CMake presets,
the `just` recipes, and Python editable builds use it by default. Avoid creating
new `build-*` directories in the repository root.

On the maintainer's Mac, `.build` is a symbolic link to
`/Users/k0959535/Library/Caches/WolfSymb/2026-WolfSymb-b26dc78fad`.
This keeps compiled output outside Dropbox and the source tree. The link is
local configuration and is not committed. On a fresh checkout, `.build` will
be an ordinary ignored directory unless an external link is created first.

To use an external location on another checkout, choose a unique directory for
that checkout and link it before configuring or installing. For example, on
macOS, with no existing `.build`:

```sh
mkdir -p "$HOME/Library/Caches/WolfSymb/my-checkout"
ln -s "$HOME/Library/Caches/WolfSymb/my-checkout" .build
```

Use separate locations for different checkouts. This cache is convenient local
storage, not a backup; preserve unique worktree changes through Git before
manually clearing it.

## Current builds

```sh
cmake --preset release
cmake --build --preset release
ctest --preset release
```

The `debug`, `neural`, `asan`, and `tsan` presets select separate build trees in
`.build/native/<preset>`. `neural` enables the optional native runtime and its
tests. Builds default to eight compiler workers; use `--parallel 2` on the build
command to lower that limit. `just test`, `just asan`, and `just tsan` use the
same locations.

Python installation remains `uv pip install -e ".[test]"`, with its build tree
in `.build/python/<wheel-tag>`. LibraryLink uses:

```sh
cmake --preset librarylink
cmake --build --preset librarylink --target wolfsymb_librarylink
```

The Wolfram package looks in `.build/native/librarylink` first, then the
archived `build-rel` location. Wolfram Library headers must be available.

## Preserved builds from 2026-10-24

All 38 former root-level build directories were moved, without deleting their
contents, to `.build/legacy/<original-name>`. This includes wheels, staged
packages, logs, source snapshots and two Git worktrees. Both worktrees were
moved using Git, preserving their uncommitted changes. File checksums were
verified across the move: 8,582 files and 3,049,650,259 bytes.

The local `.build/relocation.json` records every old/new path, file counts,
aggregate checksums, worktree status and the installed editable-finder repair.
Historical reports retain their original paths and hashes as provenance.
Their top-level `build...` paths now correspond to `.build/legacy/build...`;
historical verification scripts and saved commands may need the same translation.

Legacy CMake caches and generated test files contain their original absolute
paths. They are preserved as archives, rather than rewritten. Configure a fresh
preset build before rebuilding or using CTest. The installed development
extension and the staged neural ON/OFF binaries remain available, with their
original binary checksums.

For example, the qualified neural package is now selected with:

```sh
PYTHONPATH=".build/legacy/build-neural-round3-packages/on-final:wolf_neural_module/src:.build/legacy/build-neural-priorities-dependencies" \
  wolf_neural_module/local/venv/bin/python -m pytest wolf_neural_module/tests
```

Its corresponding OFF package is under
`.build/legacy/build-neural-round3-packages/off-final`.
