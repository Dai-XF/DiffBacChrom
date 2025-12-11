#!/usr/bin/env python3
"""
fix_itp.py

Convert repo-specific flat-bottom posres lines:
    i  2  g  r  k  L  Rx  Ry  Rz   (or any extra tokens after k)
to the GROMACS 2019-compatible form:
    i  2  g  r  k

Only affects [ position_restraints ] with funct=2; everything else is unchanged.

Usage:
  python fix_itp.py file1.itp [file2.itp ...] --inplace
  python fix_itp.py file.itp -o file_fixed.itp
"""

import argparse
from pathlib import Path

def convert_lines(lines):
    out = []
    in_posres = False
    sections = 0
    changed = 0

    for raw in lines:
        s = raw.strip()

        # Track sections
        if s.startswith('[') and s.endswith(']'):
            in_posres = (s.lower() == '[ position_restraints ]')
            if in_posres:
                sections += 1
            out.append(raw)
            continue

        if not in_posres:
            out.append(raw)
            continue

        # Inside [ position_restraints ]
        if not s or s.startswith(';') or s.startswith('#'):
            out.append(raw)
            continue

        # Split inline comment
        if ';' in raw:
            content, comment = raw.split(';', 1)
            comment = ';' + comment
        else:
            content, comment = raw, ''

        tokens = content.split()
        # Need at least: i funct g r k
        if len(tokens) >= 5 and tokens[1] == '2':
            # If there are extra tokens after k, drop them
            if len(tokens) > 5:
                # Keep first 5 tokens only
                new = "\t".join(tokens[:5])
                if comment:
                    new += " " + comment.strip()
                out.append(new)
                changed += 1
                continue
            # Already 5-field -> pass through
            out.append(raw)
            continue

        # Not funct=2 (or too few tokens) -> pass through
        out.append(raw)

    return out, sections, changed

def process_file(path: Path, inplace=False, output: Path | None = None):
    text = path.read_text()
    new_lines, nsec, nchg = convert_lines(text.splitlines())
    if inplace:
        backup = path.with_suffix(path.suffix + '.bak')
        backup.write_text(text)
        path.write_text("\n".join(new_lines) + "\n")
        print(f"[OK] Converted in place: {path}  (backup: {backup.name})  sections={nsec}  changed={nchg}")
    else:
        if output is None:
            output = path.with_name(path.stem + "_gmx2019" + path.suffix)
        output.write_text("\n".join(new_lines) + "\n")
        print(f"[OK] Wrote: {output}  sections={nsec}  changed={nchg}")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("files", nargs="+", type=Path, help=".itp files to convert")
    ap.add_argument("-o", "--output", type=Path, help="Output file (only if one input)")
    ap.add_argument("--inplace", action="store_true", help="Modify files in place (creates .bak)")
    args = ap.parse_args()

    if args.output and len(args.files) != 1:
        ap.error("-o/--output can only be used with a single input file")

    for f in args.files:
        if not f.exists():
            print(f"[ERROR] Not found: {f}")
            continue
        process_file(f, inplace=args.inplace, output=args.output)

if __name__ == "__main__":
    main()
 
