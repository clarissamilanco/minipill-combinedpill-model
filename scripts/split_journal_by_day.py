"""Split the readable build journal into one file per day.

The course's journal script (.claude/hooks/save_journal.py, kept unchanged) writes
one readable file per Claude Code session. A session that was resumed over several
days ends up as one long file. This script writes an extra, per-day view of every
session to journal/readable/by-day/, using the course script's own formatting
(claude_entry, collapse_repeats, scrub), plus an index (README.md).

It only reads journal/*.jsonl (the copies save_journal.py already made and
scrubbed); it never changes the raw logs or journal/readable/<session>.md.

Usage:  python scripts/split_journal_by_day.py
Run it after save_journal.py (e.g. after a session, before committing).
"""

import importlib.util
import json
from collections import defaultdict
from datetime import datetime
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
JOURNAL = ROOT / "journal"
OUT = JOURNAL / "readable" / "by-day"

spec = importlib.util.spec_from_file_location("save_journal", ROOT / ".claude" / "hooks" / "save_journal.py")
course = importlib.util.module_from_spec(spec)
spec.loader.exec_module(course)


def local_date(timestamp: str):
    """ISO timestamp (UTC, 'Z') -> date in this computer's time zone, or None."""
    try:
        return datetime.fromisoformat(timestamp.replace("Z", "+00:00")).astimezone().date()
    except (AttributeError, ValueError):
        return None


def split_log(log_file: Path) -> dict:
    """Readable lines of one session log, grouped by the local date each record was written."""
    days = defaultdict(list)
    current = None
    with open(log_file, encoding="utf-8") as handle:
        for raw_line in handle:
            try:
                record = json.loads(raw_line)
            except json.JSONDecodeError:
                continue
            current = local_date(record.get("timestamp")) or current
            lines = course.claude_entry(record)
            if lines and current is not None:
                days[current] += lines
    return days


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    for old in OUT.glob("*.md"):
        old.unlink()
    index = []
    for log_file in sorted(JOURNAL.glob("*.jsonl")):
        days = split_log(log_file)
        stem = log_file.stem
        for n, day in enumerate(sorted(days), start=1):
            lines = days[day]
            part = f" (day {n} of {len(days)})" if len(days) > 1 else ""
            header = (f"# Claude Code session {stem}, {day:%Y-%m-%d}{part}\n",
                      f"Per-day view made by scripts/split_journal_by_day.py. Full session: "
                      f"[../{stem}.md](../{stem}.md)\n")
            name = f"{day:%Y-%m-%d}_{stem[:8]}.md"
            text = course.scrub("\n".join(list(header) + course.collapse_repeats(lines)))
            (OUT / name).write_text(text, encoding="utf-8")
            students = sum(line.startswith("**Student:**") for line in lines)
            index.append((day, name, stem, students))
    index.sort()
    rows = [f"| {day:%Y-%m-%d} | [{name}]({name}) | `{stem[:8]}` | {students} |" for day, name, stem, students in index]
    (OUT / "README.md").write_text(
        "# Build journal by day\n\n"
        "One file per day of each Claude Code session, newest last. Made by "
        "`scripts/split_journal_by_day.py` from the course journal logs; the full "
        "session files are in `journal/readable/`.\n\n"
        "| Date | File | Session | Student messages |\n| --- | --- | --- | --- |\n"
        + "\n".join(rows) + "\n", encoding="utf-8")
    for day, name, stem, students in index:
        print(f"{day:%Y-%m-%d}  {name}  ({students} student messages)")


if __name__ == "__main__":
    main()
