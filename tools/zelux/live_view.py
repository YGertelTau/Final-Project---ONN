"""
Live view: one window showing the latest camera frame a tool took.

It only READS the file that zelux.publish() writes (ZeluxCamera(live_view=True), i.e. a
tool's --live-view); it never opens the camera, so the measuring program stays its sole
owner.  Started automatically by --live-view, or by hand in a second PowerShell:

    python tools\\zelux\\live_view.py            # watch scratch/live/latest.npz
    python tools\\zelux\\live_view.py selftest   # no hardware, no window

The red plane is auto-scaled per frame (darkest → black, brightest → white), like
ThorCam; the title gives the true counts: max …/max_count and saturated pixels.
Close the window (or Ctrl+C) to stop; the window outlives the tool that opened it.
"""

import os
import sys
import tempfile
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from zelux import LIVE_PATH, publish


def read_latest(path):
    """(img, meta dict) of the latest published frame, or None (missing / being replaced)."""
    try:
        with np.load(path) as z:
            return z["img"], {k: z[k].item() if z[k].ndim == 0 else z[k].tolist()
                              for k in z.files if k != "img"}
    except (OSError, ValueError, KeyError, EOFError):
        return None


def _title(img, meta):
    top = meta.get("max_count", 1023)
    parts = [time.strftime("%H:%M:%S", time.localtime(meta.get("t", 0)))]
    if "exposure_us" in meta:
        parts.append(f"{meta['exposure_us']:g} µs")
    parts.append(f"max {img.max():.0f}/{top}")
    parts.append(f"saturated {int((img >= top - 1).sum())}")
    if meta.get("roi") is not None:
        parts.append(f"ROI {tuple(meta['roi'])}")
    return " | ".join(parts) + " (auto scale)"


def watch(path=LIVE_PATH, poll_s=0.2):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(num="live view (red plane)")
    ax.set_title(f"waiting for frames in {os.path.abspath(path)}", fontsize=8)
    im, mtime = None, None
    while plt.fignum_exists(fig.number):
        try:
            m = os.path.getmtime(path)
        except OSError:
            m = None
        got = read_latest(path) if m is not None and m != mtime else None
        if got is not None:
            mtime = m
            img, meta = got
            if im is None or im.get_array().shape != img.shape:   # first frame or new ROI
                ax.clear()
                im = ax.imshow(img, cmap="gray")
            else:
                im.set_data(img)
            im.set_clim(img.min(), max(img.max(), img.min() + 1))   # +1: blank frame
            ax.set_title(_title(img, meta), fontsize=9)
        plt.pause(poll_s)


def _selftest():
    with tempfile.TemporaryDirectory() as d:
        path = os.path.join(d, "latest.npz")
        assert read_latest(path) is None
        img = np.arange(12, dtype=np.uint16).reshape(3, 4)
        img[0, 0] = 1022
        publish(img, path=path, exposure_us=40.0, roi=(0, 0, 7, 5), max_count=1023)
        got, meta = read_latest(path)
        assert got.shape == (3, 4) and np.array_equal(got, img), got
        assert meta["exposure_us"] == 40.0 and tuple(meta["roi"]) == (0, 0, 7, 5)
        t = _title(got, meta)
        assert "saturated 1" in t and "max 1022/1023" in t, t
        publish(img[:2], path=path)                       # replace works, meta optional
        assert read_latest(path)[0].shape == (2, 4)
        publish(img, path=os.path.join(path, "x", "y"))   # unwritable path: no exception
    print("selftest OK")


if __name__ == "__main__":
    arg = sys.argv[1] if len(sys.argv) > 1 else LIVE_PATH
    if arg == "selftest":
        _selftest()
    else:
        watch(arg)
