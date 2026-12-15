"""Launch the desktop app: python -m genomic_uniquity_pipeline.app"""
from __future__ import annotations

import os
import sys


def _windows_tool_path() -> None:
    """Put the Windows tool folder on PATH before Primer3, SeqKit, or BLAST start."""
    if sys.platform != "win32":
        return
    from .config_form import repo_root

    tools = repo_root() / "tools" / "win64"
    if not tools.is_dir():
        return
    os.environ["PATH"] = str(tools) + os.pathsep + os.environ.get("PATH", "")


def main() -> int:
    _windows_tool_path()
    try:
        from PySide6.QtWidgets import QApplication
    except ImportError:
        sys.stderr.write(
            "PySide6 is required for the desktop app.\n"
            "Install it with: pip install PySide6\n"
        )
        return 1

    from PySide6.QtGui import QIcon

    from .config_form import repo_root
    from .window import MainWindow

    app = QApplication(sys.argv)
    app.setApplicationName("Genomic Uniquity Pipeline")
    app.setApplicationDisplayName("Genomic Uniquity Pipeline")
    # macOS already takes the Dock icon from the .app bundle. Setting it again
    # from here draws that artwork edge to edge, so the icon grows once the
    # app is open. Other platforms have no bundle icon, so they still need one.
    if sys.platform != "darwin":
        icon = (
            repo_root()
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
