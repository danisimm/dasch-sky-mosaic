"""Solve WCS for plate JPGs using astroalign.

Given a plate photo (JPG) and a FITS mosaic, aligns the photo to the FITS
WCS via star pattern matching and returns a WCS header for the photo. If no
step of the solve ladder matches, the placement is estimated from the FITS
WCS instead (approximate placement), as the Lambda does.

"""
from __future__ import annotations

import logging
import multiprocessing as mp
import re
import warnings
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import astroalign as aa
import numpy as np
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
from PIL import Image, ImageOps

LOG = logging.getLogger(__name__)


def _load_plate_fits(fits_path: Path) -> tuple[WCS, tuple[int, int], Any]:
    """Return (wcs, shape, image_data) from a FITS mosaic.

    DASCH mosaics always have a single PrimaryHDU at index 0.
    """
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=FITSFixedWarning)
        with fits.open(fits_path, memmap=True) as hdul:
            hdu = hdul[0]
            raw = getattr(hdu, "data", None)
            if raw is None:
                raise RuntimeError(f"PRIMARY HDU has no data in {fits_path}")
            header = getattr(hdu, "header").copy()
            shape = (int(raw.shape[0]), int(raw.shape[1]))
            data = raw.copy()
    wcs = WCS(header)
    return wcs, shape, data


def _normalize_image(img: Any) -> Any:
    p1, p99 = np.percentile(img, (1.0, 99.0))
    if p99 <= p1:
        return img.astype(np.float32) * 0
    img = img.clip(p1, p99)
    return ((img - p1) / (p99 - p1)).astype(np.float32)


# astroalign settings used unless a ladder step changes them.
ASTROALIGN_DEFAULTS = {"max_control_points": 100, "detection_sigma": 5, "min_area": 5}

# Alignment attempts, tried in order; the first one that matches is used.
# Keep in step with SOLVE_LADDER in lambda/lambda_function.py.
# (name, flip the photo left-right?, astroalign settings to change, time limit in s)
# From the Dec 2026 survey (dev/solve_survey.py, dev/param_experiment.py):
#   - the flipped photo was the right orientation for 98.5% of solved plates;
#   - max_control_points=200 (match using the 200 brightest stars in each image
#     instead of 100) solved 123 of 281 plates the first two steps could not.
SOLVE_LADDER: list[tuple[str, bool, dict[str, Any], float]] = [
    ("flipped", True, {}, 5.0),
    ("unflipped", False, {}, 5.0),
    ("flipped_mcp200", True, {"max_control_points": 200}, 30.0),
]

# Approximate placement, used when no ladder step matches. Keep in step with
# APPROX_ROTATION_DEG / APPROX_SCALE in lambda/lambda_function.py, which has
# the notes on where the numbers come from (dev/placement_analysis.py).
# Rotation (degrees) by (photo turned relative to the FITS?, FITS file name tag).
APPROX_ROTATION_DEG: dict[tuple[bool, str], float] = {
    (False, "r0"): 0.0,   (True, "r0"): 270.0,
    (False, "r180"): 180.0, (True, "r180"): 90.0,
    (False, "r270"): 180.0, (True, "r270"): 270.0,
    (False, "r90"): 0.0,  (True, "r90"): 90.0,
}
# Scale (FITS pixels per photo pixel) by photo size (width, height), after EXIF rotation.
APPROX_SCALE: dict[tuple[int, int], float] = {
    (4912, 7360): 0.2557,
    (6144, 4912): 0.2473,
    (4912, 6144): 0.2372,
    (3872, 2592): 0.4501,
    (4608, 3680): 0.3183,
}
_FLIP = np.array([[-1.0, 0.0], [0.0, 1.0]])


def fits_rotation_tag(fits_name: str) -> str:
    """The r90 / r180 / r270 tag in a mosaic file name; "r0" if there is none."""
    m = re.search(r"_16(r\d+)?ww\.fit", fits_name)
    if m is None:
        return "unknown"
    return m.group(1) or "r0"

# Time allowed for the astroalign child process to start. Not counted in a
# step's time limit: spawn (Windows) re-imports modules, which takes seconds,
# while the Lambda (Linux, fork) starts almost instantly.
_WORKER_START_LIMIT_S = 120.0


def _astroalign_worker(src_gray: Any, fits_norm: Any, settings: dict[str, Any], conn: Any) -> None:
    """Run in a child process so a hung/slow match can actually be killed on timeout."""
    conn.send(("ready",))
    try:
        transform, (src_pts, _) = aa.find_transform(src_gray, fits_norm, **settings)
        conn.send(("ok", transform.params, float(transform.scale), float(transform.rotation), len(src_pts)))
    except Exception as exc:
        conn.send(("error", str(exc)))
    finally:
        conn.close()


def _astroalign_find_transform(
    plate_img: Any,
    fits_norm: Any,
    settings: dict[str, Any],
    timeout_s: float,
) -> tuple[Any | None, int]:
    """Find a similarity transform mapping plate-photo pixels to FITS pixels.

    Returns (transform, n_matches). Photos have dark stars so the source is
    inverted before detection. fits_norm should be pre-normalized. Gives up
    after timeout_s, counted from when the child process is ready.
    """
    src_gray = 1.0 - _normalize_image(np.array(plate_img, dtype=np.float32))

    ctx = mp.get_context("spawn")
    recv_end, send_end = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=_astroalign_worker, args=(src_gray, fits_norm, settings, send_end))
    proc.start()
    send_end.close()
    try:
        if not recv_end.poll(_WORKER_START_LIMIT_S):
            LOG.info("Astroalign failed: worker did not start")
            return None, 0
        recv_end.recv()  # ("ready",)
        if not recv_end.poll(timeout_s):
            LOG.info("Astroalign timed out after %.1fs", timeout_s)
            return None, 0
        status, *payload = recv_end.recv()
    except EOFError:
        LOG.info("Astroalign failed: worker exited without a result (exit code %s)", proc.exitcode)
        return None, 0
    finally:
        if proc.is_alive():
            proc.terminate()
        proc.join()

    if status == "error":
        LOG.info("Astroalign failed: %s", payload[0])
        return None, 0

    params, scale, rotation, n = payload
    LOG.info("Astroalign: matches=%d scale=%.5f rot_deg=%.3f", n, scale, np.degrees(rotation))
    return SimpleNamespace(params=params, scale=scale, rotation=rotation), n


def _cover_resize(
    candidate: Any,
    target_w: int,
    target_h: int,
) -> tuple[Any, float]:
    """Scale candidate image to cover (target_w, target_h), return (resized, scale)."""
    c_w, c_h = candidate.size
    scale = max(target_w / max(1, c_w), target_h / max(1, c_h))
    resized = candidate.resize(
        (max(1, int(round(c_w * scale))), max(1, int(round(c_h * scale)))),
        resample=Image.Resampling.BICUBIC,
    )
    return resized, float(scale)


def _compose_wcs_from_affine(
    reference_wcs: WCS,
    affine_a: Any,
    affine_t: Any,
) -> dict[str, Any]:
    """Compose a photo→FITS affine transform into a FITS WCS header dict."""
    if reference_wcs.wcs.has_cd():
        ref_cd = np.array(reference_wcs.wcs.cd, dtype=np.float64)
    else:
        ref_cd = (
            np.array(reference_wcs.wcs.get_pc(), dtype=np.float64)
            @ np.diag(np.array(reference_wcs.wcs.cdelt, dtype=np.float64))
        )

    ones = np.ones(2, dtype=np.float64)
    affine_a = np.array(affine_a, dtype=np.float64)
    affine_t = np.array(affine_t, dtype=np.float64)
    cd_src = ref_cd @ affine_a
    b = affine_t + ones - affine_a @ ones
    crpix_src = np.linalg.solve(affine_a, np.array(reference_wcs.wcs.crpix, dtype=np.float64) - b)

    header = reference_wcs.to_header(relax=True)
    for key in list(header.keys()):
        if key.startswith("PC") or key.startswith("CD"):
            del header[key]
    for key in ("CDELT1", "CDELT2"):
        if key in header:
            del header[key]

    header["CRPIX1"] = float(crpix_src[0])
    header["CRPIX2"] = float(crpix_src[1])
    header["CD1_1"] = float(cd_src[0, 0])
    header["CD1_2"] = float(cd_src[0, 1])
    header["CD2_1"] = float(cd_src[1, 0])
    header["CD2_2"] = float(cd_src[1, 1])
    return dict(header)


def approximate_placement(
    reference_wcs: WCS, fits_tag: str, photo_w: int, photo_h: int, fits_w: int, fits_h: int
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Estimate the photo's WCS without star matching. Returns (wcs_header, details).

    Assumes the photo is flipped and centred on the scan, with rotation from
    APPROX_ROTATION_DEG and scale from APPROX_SCALE. Raises ValueError (with the
    reason) when the tables don't cover this plate.
    """
    if photo_w == photo_h or fits_w == fits_h:
        raise ValueError(f"square image (photo {photo_w}x{photo_h}, FITS {fits_w}x{fits_h}): can't tell if turned")
    turned = (photo_w > photo_h) != (fits_w > fits_h)
    rotation = APPROX_ROTATION_DEG.get((turned, fits_tag))
    if rotation is None:
        raise ValueError(f"no rotation known for turned={turned}, FITS tag {fits_tag!r}")
    scale = APPROX_SCALE.get((photo_w, photo_h))
    if scale is None:
        raise ValueError(f"no scale known for photo size {photo_w}x{photo_h}")

    th = np.radians(rotation)
    affine_a = scale * np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]) @ _FLIP
    photo_c = np.array([(photo_w - 1) / 2, (photo_h - 1) / 2])
    fits_c = np.array([(fits_w - 1) / 2, (fits_h - 1) / 2])
    affine_t = fits_c - affine_a @ photo_c  # photo centre -> FITS centre
    details = {"turned": turned, "fits_tag": fits_tag, "rotation_deg": rotation, "scale": scale, "parity": "source_mirror"}
    return _compose_wcs_from_affine(reference_wcs, affine_a, affine_t), details


def solve_plate_wcs(
    plate_id: str,
    photo_path: Path,
    fits_path: Path,
) -> dict[str, Any]:
    """Align a plate JPG to a FITS mosaic WCS and return the result.

    Returns a dict with:
      - plate_id
      - method: "solved" (star matching) or "approximate" (estimated placement)
      - wcs_header: dict of FITS WCS keywords for the JPG
      - image_width_px, image_height_px
      - alignment_meta: solver diagnostics
    Raises RuntimeError if the FITS has no sky coordinates, or if star matching
    and approximate placement both fail.
    """
    reference_wcs, shape, fits_data = _load_plate_fits(fits_path)
    if not reference_wcs.has_celestial:
        raise RuntimeError(f"{fits_path.name} has no celestial WCS")
    target_h, target_w = shape

    fits_norm = _normalize_image(np.array(fits_data, dtype=np.float32))

    with Image.open(photo_path) as opened:
        # Browsers/WWT auto-rotate a displayed image per its EXIF orientation
        # tag; PIL doesn't. Normalize here so we solve against the same pixel
        # orientation that will actually be rendered.
        src = ImageOps.exif_transpose(opened).convert("L")
    src_w, src_h = src.size

    resized, resize_scale = _cover_resize(src, target_w, target_h)
    x0 = max(0, min((resized.width - target_w) // 2, resized.width - target_w))
    y0 = max(0, min((resized.height - target_h) // 2, resized.height - target_h))
    match_img = resized.crop((x0, y0, x0 + target_w, y0 + target_h))

    flipped_img = match_img.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
    best_header: dict[str, Any] | None = None
    best_meta: dict[str, Any] | None = None

    for step, flipped, changes, timeout_s in SOLVE_LADDER:
        settings = {**ASTROALIGN_DEFAULTS, **changes}
        LOG.info("Step %s: %s, %.0fs limit", step, settings, timeout_s)
        transform, n_matches = _astroalign_find_transform(
            flipped_img if flipped else match_img, fits_norm, settings, timeout_s
        )
        if transform is None:
            continue

        label = "source_mirror" if flipped else "source"
        if flipped:
            base_a = np.array([[-1.0, 0.0], [0.0, 1.0]], dtype=np.float64) * resize_scale
            base_t = np.array([target_w - 1.0 + x0, -y0], dtype=np.float64)
        else:
            base_a = np.eye(2, dtype=np.float64) * resize_scale
            base_t = np.array([-x0, -y0], dtype=np.float64)

        total_a = np.array(transform.params[:2, :2], dtype=np.float64) @ base_a
        total_t = (
            np.array(transform.params[:2, 2], dtype=np.float64)
            + np.array(transform.params[:2, :2], dtype=np.float64) @ base_t
        )
        best_header = _compose_wcs_from_affine(reference_wcs, total_a, total_t)
        best_meta = {
            "backend": "astroalign",
            "step": step,
            "settings": settings,
            "parity": label,
            "matches": n_matches,
            "transform_scale": float(transform.scale),
            "transform_rotation_deg": float(np.degrees(transform.rotation)),
        }
        break  # stop at the first step that matches

    if best_header is None or best_meta is None:
        # No step matched: estimate the placement instead.
        fits_tag = fits_rotation_tag(fits_path.name)
        try:
            header, details = approximate_placement(reference_wcs, fits_tag, src_w, src_h, target_w, target_h)
        except ValueError as exc:
            raise RuntimeError(
                f"No star match for {photo_path.name} in any ladder step, and approximate placement failed: {exc}"
            ) from None
        LOG.info("Approximate placement for %s: %s", plate_id, details)
        return {
            "plate_id": plate_id,
            "method": "approximate",
            "wcs_header": header,
            "image_width_px": src_w,
            "image_height_px": src_h,
            "alignment_meta": {"backend": "approximate", **details},
        }

    LOG.info("Astroalign solved at step %s (matches=%d)", best_meta["step"], best_meta["matches"])

    return {
        "plate_id": plate_id,
        "method": "solved",
        "wcs_header": best_header,
        "image_width_px": src_w,
        "image_height_px": src_h,
        "alignment_meta": best_meta,
    }
