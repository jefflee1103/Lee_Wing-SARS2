"""Helpers for the Optimise notebook."""

import sys

from bigfish_pypeline import io, segmentation, steps
from bigfish_pypeline.batch import BatchError
from bigfish_pypeline.config import ConfigError


class StepNotRun(Exception):
    """A cell was run before the step it follows finished, with a plain one-line reason."""


# Problems with the values a user has typed, or with the image: shown as one short message.
# Any other error keeps its full traceback.
PLAIN_PROBLEMS = (
    ConfigError,
    BatchError,
    steps.ChannelError,
    segmentation.LabelFileError,
    segmentation.SegmentationError,
    StepNotRun,
    io.ImageReadError,
    io.OmeroSessionEnded,
    FileNotFoundError,
    ConnectionError,
    ValueError,
)
# Problems that this package or the system words in plain English; for the others the
# name of the error is shown before the message.
_OWN_WORDS = (ConfigError, BatchError, steps.ChannelError, segmentation.LabelFileError,
              segmentation.SegmentationError, StepNotRun, io.ImageReadError, io.OmeroSessionEnded,
              FileNotFoundError, ConnectionError)

# Opening the image, then the steps of one channel, in the order their cells are run, and the
# other steps of the notebook, as they are named in a message.
CHANNEL_STEPS = {
    "image": "Step 4 (image information)",
    "channel": "Step 5 (the channel)",
    "background": "Step 6 (background and LoG filter)",
    "threshold": "Step 7 (the threshold)",
    "dense": "Step 8a (dense regions and subpixel positions)",
    "clusters": "Step 8b (clusters and measurements)",
    "assign": "Step 11 (cell assignment)",
}
OTHER_STEPS = {"segmentation": "Step 10 (segmentation)"}


class Progress:
    """Which steps of the notebook have run to the end, so that a cell never shows results
    for values that a cell before it refused.

    Each cell of a step calls `start(step)` first and `done(step)` when its results are in
    place. A cell that stops with a problem never reaches `done`, so the cells after it are
    refused (`StepNotRun`) until it has run to the end. Starting a step of a channel also
    clears the steps after it, which must then be run again. Opening the image (the first
    step) clears every step, the cells of the image included, so that no cell shows the
    channel or the cells of the image opened before. `start` takes the steps the cell needs
    beyond the one before it in the channel's order (`needs`).
    """

    def __init__(self):
        self.finished = set()
        self.order = list(CHANNEL_STEPS)
        self.names = {**CHANNEL_STEPS, **OTHER_STEPS}

    def start(self, step, needs=()):
        """Check that the steps this cell needs have run; then mark this step and the steps
        after it in the channel's order as not run."""
        position = self.order.index(step) if step in self.order else None
        required = list(needs)
        if position:
            required.insert(0, self.order[position - 1])
        for earlier in required:
            if earlier not in self.finished:
                raise StepNotRun(
                    f"{self.names[earlier]} has not run, or it stopped with a problem. "
                    "Run its cell first (after fixing the problem it showed), then run this one."
                )
        self.finished.discard(step)
        if position == 0:
            self.finished.clear()
        elif position is not None:
            self.finished -= set(self.order[position:])

    def done(self, step):
        """Mark a step as run to the end."""
        self.finished.add(step)


def channels_line(config):
    """One line naming the FISH channels the settings hold, such as
    "2 FISH channels in the settings: channels 2 (jim-exon) and 0."; the name is left out when
    empty. Channels are numbered from 0."""
    channels = [f"{channel.index} ({channel.name})" if channel.name else str(channel.index)
                for channel in config.channels]
    if len(channels) == 1:
        return f"1 FISH channel in the settings: channel {channels[0]}."
    listed = f"{', '.join(channels[:-1])} and {channels[-1]}"
    return f"{len(channels)} FISH channels in the settings: channels {listed}."


def problem_text(error):
    """One line for a problem: "Problem: " and the message, with the error's name
    before the message unless the message is the package's own plain sentence."""
    if isinstance(error, _OWN_WORDS):
        return f"Problem: {error}"
    return f"Problem: {type(error).__name__}: {error}"


def show_problems_plainly():
    """In a running notebook, show the problems of `PLAIN_PROBLEMS` as one red line
    (`problem_text`) instead of a long traceback. The cell still counts as failed.

    Returns True when this was set up, and False, doing nothing, when no IPython
    session is running.
    """
    try:
        from IPython import get_ipython
    except ImportError:
        return False
    shell = get_ipython()
    if shell is None:
        return False

    def show(shell, error_type, error, traceback, tb_offset=None):
        print(problem_text(error), file=sys.stderr)
        return []

    shell.set_custom_exc(PLAIN_PROBLEMS, show)
    return True
