"""Generate a private workspace inside each local or Slurm execution attempt."""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
import re
import shlex


def staging_path(runtime, stage: str) -> str | None:
    # Direct helpers and older custom runtimes do not implement staging.
    method = getattr(runtime, "staging_path", None)
    return method(stage) if method else None


def _shell_path(value: str) -> str:
    """Expand only simple environment references, never arbitrary shell code."""
    parts = []
    start = 0
    for match in re.finditer(r"\$(?:\{([a-zA-Z_]\w*)\}|([a-zA-Z_]\w*))", value, re.ASCII):
        name = match[1] or match[2]
        parts.append(shlex.quote(value[start:match.start()]))
        parts.append('"${' + name + ':?node-local directory variable missing or empty}"')
        start = match.end()
    return "".join(parts) + shlex.quote(value[start:])


@dataclass
class StageIO:
    """Paths returned by input() are relative to the job's disposable workspace."""

    root: str
    destination: Path
    inputs: dict[Path, Path] = field(default_factory=dict)

    def input(self, source: Path, directory: str = "inputs") -> Path:
        source = Path(source).absolute()
        local = Path(directory) / source.name
        if self.inputs.setdefault(local, source) != source:
            raise ValueError(f"Two staged inputs have the same path: {local}")
        return local

    def run(self, runtime, stage, sample, command, *, outputs=(), fastqs=False):
        """Publish one complete output family, e.g. either bt2 or bt2l, never both."""
        copies = []
        for local, source in self.inputs.items():
            copies.append(shlex.join(["mkdir", "-p", str(local.parent)]))
            copies.append(shlex.join(["cp", str(source), str(local)]))
        if fastqs:
            select = "shopt -s nullglob\nfiles=(out/*.fastq)"
        else:
            branches = []
            for family in outputs:
                files = [shlex.quote(str(Path("out") / p.name)) for p in family]
                if not files:
                    raise ValueError("Empty staged output family.")
                test = " && ".join(f"[[ -s {name} ]]" for name in files)
                keyword = "elif" if branches else "if"
                branches.append(f"{keyword} {test}; then files=({' '.join(files)})")
            if not branches:
                raise ValueError("Staging requires declared outputs.")
            select = "\n".join(branches) + "\nfi"
        prefix = re.sub(r"[^A-Za-z0-9_.-]", "_", sample)[:48]
        script = "\n".join([
            "set -euo pipefail",
            "root=" + _shell_path(self.root),
            "destination=" + shlex.quote(str(self.destination.absolute())),
            f"label=metatrawl-{prefix}-{stage}",
            _SETUP,
            "stage_command() {",
            *copies,
            command,
            "}",
            "run_step stage_command",
            "files=()",
            select,
            _PUBLISH,
        ])
        runtime.run_shell(stage, "exec bash -c " + shlex.quote(script), sample=sample)


_SETUP = r"""
work=''
publish=''
child=''
# Bash defers traps for foreground commands. Wait on a separate process
# group instead, so cancellation also reaches pipelines and long copies.
run_step() {
    set -m
    (set +m; "$@") &
    child=$!
    wait "$child"
    child=''
    set +m
}
cleanup() {
    rc=$?
    trap - EXIT
    trap '' HUP INT TERM
    if [[ -n "$child" ]]; then
        kill -TERM -- "-$child" 2>/dev/null || true
        wait "$child" 2>/dev/null || true
    fi
    if [[ -n "$publish" ]]; then rm -rf -- "$publish" || rc=1; fi
    if [[ -n "$work" ]]; then rm -rf -- "$work" || rc=1; fi
    exit "$rc"
}
trap cleanup EXIT
trap 'exit 129' HUP
trap 'exit 130' INT
trap 'exit 143' TERM
export PYENV_DIR="${PYENV_DIR:-$PWD}"
root=$(CDPATH='' cd -- "$root" && pwd -P)
work=$(mktemp -d "$root/$label.XXXXXXXX")
cd -- "$work"
export TMPDIR="$work" TEMP="$work" TMP="$work" BWA_INDEX_TMPDIR="$work"
mkdir out
"""

_PUBLISH = r"""
if (( ${#files[@]} == 0 )); then
    echo "$label: missing or incomplete staged outputs" >&2
    exit 1
fi
for file in "${files[@]}"; do
    if [[ ! -f "$file" || ! -s "$file" || -L "$file" ]]; then
        echo "$label: invalid staged output $file" >&2
        exit 1
    fi
done
publish=$(mktemp -d "$destination/.metatrawl-publish.XXXXXXXX")
run_step cp "${files[@]}" "$publish/"
for file in "${files[@]}"; do
    name=${file##*/}
    mv -f "$publish/$name" "$destination/$name"
done
"""
