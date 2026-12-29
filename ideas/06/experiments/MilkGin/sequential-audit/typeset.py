"""Render the Markdown drafts to standalone HTML and optionally print PDF via Edge/Chrome."""

from __future__ import annotations

import argparse
import html
import re
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent

CSS = """
@page { size: A4; margin: 17mm 15mm 16mm 15mm; }
* { box-sizing: border-box; }
body { font-family: "Microsoft YaHei", "SimSun", "Noto Serif CJK SC", serif;
       font-size: 10.5pt; line-height: 1.62; color: #111; max-width: none; margin: 0; }
h1 { font-size: 19pt; line-height: 1.3; margin: 0 0 10pt; text-align: center; }
h2 { font-size: 13.5pt; margin: 16pt 0 6pt; border-bottom: 1px solid #999; padding-bottom: 3pt; }
h3 { font-size: 11.8pt; margin: 12pt 0 4pt; }
h4 { font-size: 10.8pt; margin: 9pt 0 3pt; }
p { margin: 4pt 0; text-align: justify; }
ul, ol { margin: 4pt 0 5pt 18pt; padding: 0; }
li { margin: 2pt 0; }
code { font-family: "Consolas", "Courier New", monospace; font-size: 9.2pt; background: #f2f2f2; padding: 0 2pt; }
pre { font-family: "Consolas", "Courier New", monospace; font-size: 8.8pt; background: #f6f6f6;
      border: 1px solid #ddd; padding: 6pt; white-space: pre-wrap; page-break-inside: avoid; }
table { border-collapse: collapse; width: 100%; margin: 6pt 0 9pt; font-size: 8.3pt; line-height: 1.42; page-break-inside: auto; }
thead { display: table-header-group; }
tr { page-break-inside: avoid; }
th, td { border: 0.5pt solid #888; padding: 2.5pt 3.5pt; vertical-align: top; text-align: left; word-break: break-word; }
th { background: #eeeeee; font-weight: 600; }
hr { border: none; border-top: 0.5pt solid #999; margin: 12pt 0; }
.formula { font-family: "Cambria Math", "STIX Two Math", "Consolas", serif; text-align: center;
           margin: 6pt 0; padding: 4pt; background: #fafafa; border-left: 2pt solid #bbb; font-size: 10pt; }
blockquote { margin: 6pt 12pt; padding: 3pt 8pt; border-left: 2pt solid #999; color: #333; }
"""


def inline(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"`([^`]+)`", r"<code>\1</code>", text)
    text = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r'<a href="\2">\1</a>', text)
    return text


def is_table_sep(line: str) -> bool:
    s = line.strip()
    return bool(s) and set(s.replace("|", "").replace(":", "").replace("-", "").strip()) == set()


def split_row(line: str) -> list[str]:
    s = line.strip()
    if s.startswith("|"):
        s = s[1:]
    if s.endswith("|"):
        s = s[:-1]
    return [c.strip() for c in s.split("|")]


def render_table(rows: list[str]) -> str:
    head = split_row(rows[0])
    out = ["<table><thead><tr>" + "".join(f"<th>{inline(c)}</th>" for c in head) + "</tr></thead><tbody>"]
    for row in rows[2:]:
        if not row.strip():
            continue
        cells = split_row(row)
        if len(cells) < len(head):
            cells += [""] * (len(head) - len(cells))
        out.append("<tr>" + "".join(f"<td>{inline(c)}</td>" for c in cells[: len(head)]) + "</tr>")
    out.append("</tbody></table>")
    return "".join(out)


def convert(md: str, title: str) -> str:
    lines = md.replace("\r\n", "\n").split("\n")
    body: list[str] = []
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        stripped = line.strip()
        if not stripped:
            i += 1
            continue
        if stripped.startswith("```"):
            i += 1
            block = []
            while i < n and not lines[i].strip().startswith("```"):
                block.append(lines[i])
                i += 1
            i += 1
            body.append("<pre>" + html.escape("\n".join(block)) + "</pre>")
            continue
        if stripped.startswith("$$"):
            block = []
            if stripped[2:].strip():
                block.append(stripped[2:].strip())
                i += 1
            else:
                i += 1
                while i < n and not lines[i].strip().startswith("$$"):
                    block.append(lines[i])
                    i += 1
                i += 1
            body.append('<div class="formula">' + html.escape(" ".join(block).strip()) + "</div>")
            continue
        if stripped.startswith("|") and i + 1 < n and is_table_sep(lines[i + 1]):
            rows = []
            while i < n and lines[i].strip().startswith("|"):
                rows.append(lines[i])
                i += 1
            body.append(render_table(rows))
            continue
        if re.match(r"^#{1,4}\s+", stripped):
            m = re.match(r"^(#{1,4})\s+(.*)$", stripped)
            level = len(m.group(1))
            body.append(f"<h{level}>{inline(m.group(2))}</h{level}>")
            i += 1
            continue
        if stripped in ("---", "***", "___"):
            body.append("<hr>")
            i += 1
            continue
        if re.match(r"^[-*]\s+", stripped):
            items = []
            while i < n and re.match(r"^\s*[-*]\s+", lines[i]):
                items.append(re.sub(r"^\s*[-*]\s+", "", lines[i]))
                i += 1
            body.append("<ul>" + "".join(f"<li>{inline(x)}</li>" for x in items) + "</ul>")
            continue
        if re.match(r"^\d+\.\s+", stripped):
            items = []
            while i < n and re.match(r"^\s*\d+\.\s+", lines[i]):
                items.append(re.sub(r"^\s*\d+\.\s+", "", lines[i]))
                i += 1
            body.append("<ol>" + "".join(f"<li>{inline(x)}</li>" for x in items) + "</ol>")
            continue
        if stripped.startswith(">"):
            block = []
            while i < n and lines[i].strip().startswith(">"):
                block.append(lines[i].strip()[1:].strip())
                i += 1
            body.append("<blockquote>" + "<br>".join(inline(x) for x in block) + "</blockquote>")
            continue
        if line.startswith("    "):
            pre = []
            while i < n and (lines[i].startswith("    ") or not lines[i].strip()):
                pre.append(lines[i][4:] if lines[i].startswith("    ") else "")
                i += 1
            body.append("<pre>" + html.escape("\n".join(pre).rstrip()) + "</pre>")
            continue
        para = []
        while i < n and lines[i].strip() and not re.match(r"^(#{1,4}\s+|[-*]\s+|\d+\.\s+|```|\$\$|\||>)", lines[i].strip()):
            para.append(lines[i].strip())
            i += 1
        body.append("<p>" + inline(" ".join(para)) + "</p>")
    return (
        "<!doctype html><html lang=\"zh-CN\"><head><meta charset=\"utf-8\">"
        f"<title>{html.escape(title)}</title><style>{CSS}</style></head><body>"
        + "\n".join(body)
        + "</body></html>"
    )


def find_browser() -> str:
    candidates = [
        Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"),
        Path(r"C:\Program Files\Microsoft\Edge\Application\msedge.exe"),
        Path(r"C:\Program Files\Google\Chrome\Application\chrome.exe"),
        Path(r"C:\Program Files (x86)\Google\Chrome\Application\chrome.exe"),
    ]
    for cand in candidates:
        if cand.is_file():
            return str(cand)
    raise FileNotFoundError("No local Edge/Chrome browser found for --pdf printing")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output_html", type=Path)
    parser.add_argument("--pdf", type=Path, default=None)
    args = parser.parse_args()
    src = args.input if args.input.is_absolute() else HERE / args.input
    out_html = args.output_html if args.output_html.is_absolute() else HERE / args.output_html
    md = src.read_text(encoding="utf-8")
    title = md.splitlines()[0].lstrip("# ").strip() if md else src.stem
    out_html.write_text(convert(md, title), encoding="utf-8")
    print(f"Wrote {out_html.name} ({out_html.stat().st_size} bytes)")
    if args.pdf:
        out_pdf = args.pdf if args.pdf.is_absolute() else HERE / args.pdf
        browser = find_browser()
        subprocess.run(
            [browser, "--headless=new", "--disable-gpu", "--no-pdf-header-footer",
             f"--print-to-pdf={out_pdf}", out_html.resolve().as_uri()],
            check=True,
            timeout=120,
        )
        print(f"Wrote {out_pdf.name} ({out_pdf.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())