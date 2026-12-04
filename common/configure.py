#!/usr/bin/env python3
"""Set top-level keys of a pipeline config.yaml in place, keeping its comments.

Usage: configure.py config.yaml key=VALUE [key=VALUE ...]
VALUE is read as YAML (true, 8, "text", [a, b]) and written back on one line;
a block list under the key (lines "  - x") is replaced. Unknown keys are
appended at the end. The result must load as YAML, else nothing is written.
"""
import re, sys
import yaml

def flow(value):
    if isinstance(value, str):
        return yaml.safe_dump(value, default_style='"').strip()
    return yaml.safe_dump(value, default_flow_style=True, width=10**6).strip().removesuffix("\n...").strip()

def main(path, pairs):
    lines = open(path).read().split("\n")
    for pair in pairs:
        key, _, raw = pair.partition("=")
        value = yaml.safe_load(raw) if raw != "" else ""
        new = f"{key}: {flow(value)}"
        pat = re.compile(rf"^{re.escape(key)}:(\s|$)")
        idx = next((i for i, l in enumerate(lines) if pat.match(l)), None)
        if idx is None:
            lines.append(new)
            continue
        m = re.search(r"\s+#.*$", lines[idx].split(":", 1)[1])
        comment = m.group(0) if m and not lines[idx].split(":", 1)[1].strip().startswith(("'", '"')) else ""
        j = idx + 1
        while j < len(lines) and re.match(r"^\s+(-|\S+:)", lines[j]) and not lines[j].lstrip().startswith("#"):
            j += 1   # block list / mapping that belonged to the old value
        lines[idx:j] = [new + comment]
    text = "\n".join(lines)
    yaml.safe_load(text)
    open(path, "w").write(text)

if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2:])
