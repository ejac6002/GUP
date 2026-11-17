"""Launch the desktop app: python -m genomic_uniquity_pipeline.app"""
from __future__ import annotations

import sys


def main() -> int:
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        sys.stderr.write(
            "PySide6 is required for the desktop app.\n"
            "Install it with: pip install PySide6\n"
        )
        return 1
    from pathlib import Path

    from PySide6.QtGui import QIcon

    from .window import MainWindow

    app = QApplication(sys.argv)
    app.setApplicationName("Genomic Uniquity Pipeline")
    app.setApplicationDisplayName("Genomic Uniquity Pipeline")
    icon = (
        Path(__file__).resolve().parents[2]
        / "Genomic Uniquity Pipeline.app"
        / "Contents"
        / "Resources"
        / "applet.icns"
    )
    if icon.is_file():
        app.setWindowIcon(QIcon(str(icon)))
    window = MainWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
