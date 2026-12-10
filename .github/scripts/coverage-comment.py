"""Print the pull-request comment of the CI coverage job (markdown).

usage: coverage-comment.py coverage.xml diff-coverage.json coverage.txt
"""
import json
import sys
import xml.etree.ElementTree as ET

xml_path, diff_path, txt_path = sys.argv[1:4]

total = ET.parse(xml_path).getroot()
covered, valid = int(total.get("lines-covered")), int(total.get("lines-valid"))

diff = json.load(open(diff_path))
changed = diff["total_num_lines"]
missing = diff["total_num_violations"]


def pct(part, whole):
    return f"{100 * part / whole:.1f}%"


print("## Coverage\n")
print("| | Lines | Covered |")
print("|---|---|---|")
print(f"| Bindings (`src/`) | {valid} | **{pct(covered, valid)}** ({covered}) |")
if changed:
    print(f"| Lines changed in this PR | {changed} | "
          f"**{pct(changed - missing, changed)}** ({changed - missing}) |")
else:
    print("| Lines changed in this PR | 0 | no compiled line of `src/` changed |")

uncovered = {name: stats["violation_lines"]
             for name, stats in diff["src_stats"].items() if stats["violation_lines"]}
if uncovered:
    print("\nChanged lines that no test runs:\n")
    for name, lines in sorted(uncovered.items()):
        print(f"- `{name}`: {', '.join(map(str, lines))}")

print("\n<details><summary>Per file</summary>\n")
print("```")
print(open(txt_path).read().rstrip())
print("```\n</details>\n")
print("<sub>Line coverage of the binding sources of pygenogrove under `src/`, from the "
      "tests on Linux. genogrove itself is not measured. A `.def(...)` line runs at "
      "import, so it counts as covered without a test.</sub>")
