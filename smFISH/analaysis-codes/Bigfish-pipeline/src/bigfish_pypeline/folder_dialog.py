"""The system's own folder dialog, run as a small program of its own.

On macOS the dialog is the system's own chooser, shown by `osascript` (`mac_command`). On
Windows and Linux it is the `tkinter` dialog of this module:

    python -m bigfish_pypeline.folder_dialog [START_FOLDER]

The folder chosen is written to the standard output, in UTF-8, on one line. Nothing is
written when the dialog is closed without a choice. When the dialog cannot be shown the
reason is written to the standard error and the exit code is `NOT_AVAILABLE`.

The dialog runs in a process of its own because `tkinter` must run in the main thread of
its process, and the app that asks for it serves each browser tab from another thread.
"""

import os
import sys
import threading
import time
from pathlib import Path

NOT_AVAILABLE = 3
TITLE = "Choose a folder"
WATCH_SECONDS = 1.0

# The macOS chooser. The start folder comes as an argument of the script, never inside its
# text. `activate` brings the chooser to the front; it sends no Apple event to another
# application, so macOS asks for no permission. Cancel (error -128) gives an empty line,
# as a cancelled dialog does on the other systems.
MAC_SCRIPT = """on run argv
    activate
    try
        if (count of argv) > 0 then
            set chosen to choose folder with prompt "Choose a folder" default location (POSIX file (item 1 of argv))
        else
            set chosen to choose folder with prompt "Choose a folder"
        end if
    on error number -128
        return ""
    end try
    return POSIX path of chosen
end run"""


def mac_command(start=None):
    """The command that shows the macOS chooser, opening in `start` when it is given. It writes
    the folder chosen on one line (with a slash at its end), or an empty line after Cancel."""
    command = ["osascript", "-e", MAC_SCRIPT]
    if start is not None:
        command.append(str(start))
    return command


def display_problem(platform=None, environment=None):
    """The reason no window can be shown on this computer, or None.

    Only Linux can lack a display: macOS and Windows always have one.
    """
    platform = sys.platform if platform is None else platform
    environment = os.environ if environment is None else environment
    if platform.startswith("linux") and not (
        environment.get("DISPLAY") or environment.get("WAYLAND_DISPLAY")
    ):
        return "This computer has no screen to show a folder dialog on."
    return None


def _start_folder(text):
    """The folder the dialog opens in: the one given when it exists, otherwise the home folder."""
    try:
        folder = Path(text).expanduser()
        if text and folder.is_dir():
            return str(folder)
    except (OSError, ValueError, RuntimeError):
        pass
    return str(Path.home())


def _exit_with_parent(parent):
    """Stop this program when the program that started it has ended, so that a dialog is
    never left open on its own. Where the parent cannot be told apart from its process
    number (Windows) nothing is done."""
    if os.name != "posix":
        return

    def watch():
        while True:
            time.sleep(WATCH_SECONDS)
            if os.getppid() != parent:
                os._exit(NOT_AVAILABLE)

    threading.Thread(target=watch, daemon=True).start()


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    start = _start_folder(argv[0] if argv else "")

    problem = display_problem()
    if problem:
        print(problem, file=sys.stderr)
        return NOT_AVAILABLE
    try:
        import tkinter
        from tkinter import filedialog
    except ImportError:
        print("This Python has no `tkinter`, which the folder dialog needs.", file=sys.stderr)
        return NOT_AVAILABLE

    _exit_with_parent(os.getppid())
    try:
        root = tkinter.Tk()
    except tkinter.TclError as error:
        print(f"The folder dialog could not be opened: {error}", file=sys.stderr)
        return NOT_AVAILABLE
    try:
        # The window that owns the dialog stays hidden and above all others, so that the
        # dialog is not left behind the browser.
        root.withdraw()
        root.attributes("-topmost", True)
        root.update()
        root.lift()
        root.focus_force()
        chosen = filedialog.askdirectory(parent=root, initialdir=start, title=TITLE, mustexist=True)
    finally:
        root.destroy()
    if chosen:
        sys.stdout.buffer.write(str(chosen).encode("utf-8") + b"\n")
        sys.stdout.buffer.flush()
    return 0


if __name__ == "__main__":
    sys.exit(main())
