#!/usr/bin/env python
"""Combine the two epsilon plots of every sample into one PDF page per sample.

For each ``<root>/<sample>/`` folder the score plot written by cluster_reads.py
(``<sample>_silhouette.png``) is stacked above the mutation-count plot written by
mutations_per_eps.py (``<sample>_mut_eps.png``), with the x axes lined up.

Example
-------
python scripts/combine_eps_plots.py ClusterCV/ -o ClusterCV/eps_plots.pdf
"""
import argparse
import numpy as np
from PIL import Image
import glob
import os

import tempfile

try:
    import img2pdf
    HAVE_IMG2PDF = True
except ImportError:
    HAVE_IMG2PDF = False
try:
    from pypdf import PdfReader, PdfWriter

    HAVE_PYPDF = True
except ImportError:
    HAVE_PYPDF = False

# ---------- settings ----------
DARK_THRESHOLD = 120     # pixel value below this counts as "ink" (dark line/text)
ROW_FRAC_MIN = 0.75       # min darkness fraction of a row to count as horizontal spine
COL_FRAC_MIN = 0.75       # min darkness fraction of a column to count as vertical spine
GAP_PAD = 40             # white gap (px) between the two images in the output
# --------------------------------


def to_gray(img):
    return np.array(img.convert("L"))


def group_consecutive(idx, max_gap=2):
    if len(idx) == 0:
        return []
    groups, start, prev = [], idx[0], idx[0]
    for i in idx[1:]:
        if i - prev > max_gap:
            groups.append((start, prev))
            start = i
        prev = i
    groups.append((start, prev))
    return groups


def find_axis_box(gray):
    """
    Returns the pixel coordinates (left, right, top, bottom) of the bounding
    box of the bottom-most subplot in the image -- i.e. the axes that carries
    the Epsilon x-axis and its tick labels.
    """
    dark = gray < DARK_THRESHOLD

    row_frac = dark.mean(axis=1)
    row_groups = group_consecutive(np.where(row_frac > ROW_FRAC_MIN)[0])
    if len(row_groups) < 2:
        raise RuntimeError("Could not detect subplot horizontal spines.")
    top_row = row_groups[-2][0]
    bottom_row = row_groups[-1][1]

    sub_dark = dark[top_row:bottom_row + 1, :]
    col_frac = sub_dark.mean(axis=0)
    col_groups = group_consecutive(np.where(col_frac > COL_FRAC_MIN)[0])
    if len(col_groups) < 2:
        raise RuntimeError("Could not detect subplot vertical spines.")
    left_col = col_groups[0][0]
    right_col = col_groups[-1][1]

    return left_col, right_col, top_row, bottom_row


def scale_bottom_to_match(img_top, img_bottom):
    """
    Uniformly scales img_bottom so that the pixel width of its Epsilon axis
    (distance between the left and right plot edges) exactly matches img_top's.
    """
    gray_top = to_gray(img_top)
    gray_bot = to_gray(img_bottom)

    l1, r1, t1, b1 = find_axis_box(gray_top)
    l2, r2, t2, b2 = find_axis_box(gray_bot)

    scale = (r1 - l1) / (r2 - l2)

    new_size = (max(1, int(round(img_bottom.width * scale))),
                max(1, int(round(img_bottom.height * scale))))
    img_bottom_scaled = img_bottom.resize(new_size, Image.LANCZOS)

    l2s, r2s = int(round(l2 * scale)), int(round(r2 * scale))
    return img_bottom_scaled, (l1, r1), (l2s, r2s)


def stack_pair(img_top, img_bottom):
    img_bottom, (l1, r1), (l2, r2) = scale_bottom_to_match(img_top, img_bottom)

    shift = l1 - l2  # horizontal offset needed so the plots' left edges align

    top_x = max(-shift, 0)
    bottom_x = max(shift, 0)

    canvas_w = max(top_x + img_top.width, bottom_x + img_bottom.width)
    canvas_h = img_top.height + GAP_PAD + img_bottom.height
    canvas = Image.new("RGB", (canvas_w, canvas_h), "white")

    canvas.paste(img_top, (top_x, 0))
    canvas.paste(img_bottom, (bottom_x, img_top.height + GAP_PAD))
    return canvas

def get_subfolders(root):
    return sorted(os.path.join(root, f) for f in os.listdir(root) if os.path.isdir(os.path.join(root, f)))


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("root", help="folder with one sub-folder per sample")
    p.add_argument("-o", "--output", required=True, help="output PDF")
    p.add_argument("--top-suffix", default="_silhouette.png")
    p.add_argument("--bottom-suffix", default="_mut_eps.png")
    p.add_argument("--append", action="store_true", help="append pages to an existing PDF")
    args = p.parse_args(argv)

    pages = []
    for sample_dir in get_subfolders(args.root):
        sample = os.path.basename(sample_dir)
        top = os.path.join(sample_dir, sample + args.top_suffix)
        bottom = os.path.join(sample_dir, sample + args.bottom_suffix)
        if not (os.path.exists(top) and os.path.exists(bottom)):
            print(f"[skip] {sample}: missing {args.top_suffix} or {args.bottom_suffix}")
            continue
        pages.append(stack_pair(Image.open(top).convert("RGB"), Image.open(bottom).convert("RGB")))
        print(f"[OK] {sample}")
    if not pages:
        raise SystemExit("no matching plot pairs found")

    if HAVE_IMG2PDF:
        with tempfile.TemporaryDirectory() as tmpdir:
            png_paths = []
            for i, page in enumerate(pages):
                path = os.path.join(tmpdir, f"page_{i:03d}.png")
                page.save(path, format="PNG")
                png_paths.append(path)
            new_pdf_bytes = img2pdf.convert(png_paths)
    else:
        buf_path = args.output + ".new_tmp.pdf"
        pages[0].save(buf_path, save_all=True, append_images=pages[1:])
        with open(buf_path, "rb") as f:
            new_pdf_bytes = f.read()
        os.remove(buf_path)

    if args.append and HAVE_PYPDF and os.path.exists(args.output):
        writer = PdfWriter()
        for page in PdfReader(args.output).pages:
            writer.add_page(page)
        with tempfile.NamedTemporaryFile(suffix=".pdf", delete=False) as tmp:
            tmp.write(new_pdf_bytes)
            tmp_path = tmp.name
        for page in PdfReader(tmp_path).pages:
            writer.add_page(page)
        os.remove(tmp_path)
        with open(args.output, "wb") as f:
            writer.write(f)
    else:
        with open(args.output, "wb") as f:
            f.write(new_pdf_bytes)
    print("PDF saved at:", args.output)


if __name__ == "__main__":
    main()
