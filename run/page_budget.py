"""Pages per chapter of the submittal against its budget (log ch. 24.2).

Reads the .aux file of latex/submittal.tex, where \\chapterstart{key} left
the page and the vertical position of each chapter start, and prints the
length of each chapter in pages (to a tenth) next to its budget.
`make report` runs it after the build; by hand:

    python run/page_budget.py build/submittal.aux

Needs only the Python standard library.
"""

import re
import sys

# key, chapter, budget in pages; in the order of the document
BUDGET = [
    ("introduction", "1 Introduction", 1.5),
    ("xray", "2 X-ray CT in brief", 1.5),
    ("scans", "3 Rods and scans", 2.0),
    ("campaign2024", "4 First campaign (2024)", 3.0),
    ("denoising", "5 Noise and denoising", 2.5),
    ("materials", "6 Grey levels and materials", 2.5),
    ("pockets", "7 The search for air pockets", 3.5),
    ("discussion", "8 Discussion", 1.5),
    ("conclusions", "9 Conclusions", 0.5),
    ("declarations", "Declarations", 0.25),
    ("appendixA", "A The toolkit", 2.0),
    ("appendixB", "B Candidate list", 1.0),
    ("references", "References", None),
    ("end", None, None),
]
PAPER_HEIGHT_SP = 297 / 25.4 * 72.27 * 65536   # A4 height in TeX scaled points


def positions(aux_text):
    """Chapter start in pages from the top of page 1, by key."""
    pages = {k: int(p) for k, p in re.findall(r"\\newlabel\{budget-([^}]+)\}\{\{[^}]*\}\{(\d+)\}", aux_text)}
    ys = {k: int(y) for k, y in re.findall(r"\\zref@newlabel\{budget-([^}]+)\}\{.*?\\posy\{(-?\d+)\}", aux_text)}
    return {k: pages[k] - 1 + (PAPER_HEIGHT_SP - ys[k]) / PAPER_HEIGHT_SP for k in pages if k in ys}


def main():
    aux = open(sys.argv[1] if len(sys.argv) > 1 else "build/submittal.aux", encoding="utf-8", errors="replace").read()
    pos = positions(aux)
    print(f"{'Chapter':32s} {'pages':>6s} {'budget':>7s}")
    total = budget_total = 0.0
    for (key, name, budget), (next_key, _, _) in zip(BUDGET, BUDGET[1:]):
        if key not in pos or next_key not in pos:
            print(f"{name:32s}  (no position; run the build twice)")
            continue
        length = pos[next_key] - pos[key]
        b = f"{budget:7.2f}" if budget is not None else "      -"
        flag = "  over" if budget is not None and length > budget + 0.25 else ""
        print(f"{name:32s} {length:6.1f} {b}{flag}")
        if budget is not None:
            total += length
            budget_total += budget
    print(f"{'Total (without references)':32s} {total:6.1f} {budget_total:7.2f}")
    if "introduction" in pos:
        print(f"{'Front matter (title to ch. 1)':32s} {pos['introduction']:6.1f}")


if __name__ == "__main__":
    main()
