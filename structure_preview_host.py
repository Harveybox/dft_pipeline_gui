"""Native host for the local 3Dmol.js structure preview."""

from __future__ import annotations

import sys
from pathlib import Path

import webview


def main() -> int:
    if len(sys.argv) != 2:
        print("Usage: structure_preview_host.py <preview.html>", file=sys.stderr)
        return 2
    html_path = Path(sys.argv[1]).expanduser().resolve()
    if not html_path.is_file():
        print(f"Preview file not found: {html_path}", file=sys.stderr)
        return 2
    webview.create_window(
        "DFT 3D structure review",
        url=html_path.as_uri(),
        width=1280,
        height=860,
        min_size=(900, 620),
        resizable=True,
    )
    webview.start(gui="edgechromium", debug=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
