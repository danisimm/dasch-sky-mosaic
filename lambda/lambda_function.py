"""AWS Lambda: open a DASCH plate JPG in the WorldWide Telescope webclient.

Requests:
  <function-url>/?plate=b02312              -> 302 redirect to the WWT webclient (a plain link);
                                               on failure, a short HTML page with the reason
  <function-url>/?plate=b02312&format=wtml  -> WTML for that plate (what the webclient loads)
  <function-url>/?plate=b02312&format=json  -> JSON for the web page's button (CORS enabled):
      success: {"ok": true, "plate", "method": "solved" | "approximate", "wwt_url", "wtml", "result"}
      failure: {"ok": false, "plate", "reason", "message"}   (HTTP 4xx/5xx)
      reason is one of ERROR_MESSAGES' keys; message is meant to be shown to users.

Steps:
  1. If the plate was placed before, load the saved WCS from S3.
  2. Otherwise read the plate JPG and its FITS mosaic from S3 into memory, align
     them with astroalign to get the JPG's WCS, and save it to S3. Alignment
     tries the steps in SOLVE_LADDER in order and stops at the first match.
  3. If no step matches, estimate the placement from the FITS WCS (approximate
     placement, see APPROX_* below). It is saved and shown like a solve, but
     labelled as approximate.
  4. Redirect to WWT with ?wtml=<this function>?plate=...&format=wtml. The WTML is
     generated on each request, with a fresh presigned URL for the JPG, so the public
     link contains no signed URL and never goes stale.

Plates that get an approximate placement, and plates that can't be placed at
all, are written to <RESULTS_PREFIX>review/approximate/ and review/failed/ in
the results bucket for review.

S3 access comes from the Lambda's IAM role; there are no credentials in this file.
"""
from __future__ import annotations

import html
import io
import json
import logging
import multiprocessing as mp
import os
import re
import time
import warnings
from datetime import datetime, timezone
from typing import Any
from urllib.parse import urlencode
from xml.etree import ElementTree as ET

import boto3
import numpy as np
from botocore.exceptions import ClientError
from astropy.io import fits
from astropy.wcs import FITSFixedWarning, WCS
from PIL import Image, ImageOps
from wwt_data_formats.imageset import ImageSet as WwtImageSet

LOG = logging.getLogger()
LOG.setLevel(logging.INFO)

PLATES_BUCKET = os.environ.get("PLATES_BUCKET", "dasch-prod-user")
RESULTS_BUCKET = os.environ.get("RESULTS_BUCKET", PLATES_BUCKET)
RESULTS_PREFIX = os.environ.get("RESULTS_PREFIX", "wwt-wcs/")
IMAGE_URL_EXPIRY_S = int(os.environ.get("IMAGE_URL_EXPIRY_S", "43200"))  # 12 h
# Which web pages may read format=json responses. "*" = any; or e.g. "https://example.org".
CORS_ALLOW_ORIGIN = os.environ.get("CORS_ALLOW_ORIGIN", "*")

PLATE_ID_RE = re.compile(r"^[a-z]{1,5}\d{5}$")

# astroalign settings used unless a ladder step changes them.
ASTROALIGN_DEFAULTS = {"max_control_points": 100, "detection_sigma": 5, "min_area": 5}

# Alignment attempts, tried in order; the first one that matches is used.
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
# The Lambda's own timeout must cover the downloads plus every step (about 40 s
# of alignment in the worst case).

# Approximate placement, used when no ladder step matches. The photo is assumed
# flipped and centred on the scan; rotation and scale come from these tables,
# measured on 498 solved plates (dev/placement_analysis.py, Dec 2026). Leave-one-
# out test on solved plates: median error 1.6% of the field diagonal, 92% within 5%.
#
# Rotation (degrees) by (photo turned relative to the FITS?, FITS file name tag).
# "Turned" = one image is landscape and the other portrait. The tag is the r90 /
# r180 / r270 in the mosaic name (..._16r90ww.fit.fz); no tag = "r0".
APPROX_ROTATION_DEG: dict[tuple[bool, str], float] = {
    (False, "r0"): 0.0,   (True, "r0"): 270.0,    # 155/158 and 132/133 plates
    (False, "r180"): 180.0, (True, "r180"): 90.0,  # 85/85 and 79/80
    (False, "r270"): 180.0, (True, "r270"): 270.0,  # 16/16 and 13/13
    (False, "r90"): 0.0,  (True, "r90"): 90.0,     # 8/9 and 3/4 (few plates)
}
# Scale (FITS pixels per photo pixel) by photo size (width, height), after EXIF rotation.
APPROX_SCALE: dict[tuple[int, int], float] = {
    (4912, 7360): 0.2557,  # 223 plates
    (6144, 4912): 0.2473,  # 200
    (4912, 6144): 0.2372,  # 38
    (3872, 2592): 0.4501,  # 29
    (4608, 3680): 0.3183,  # 8
}

# Reason codes for failures, with the message shown to users.
ERROR_MESSAGES: dict[str, tuple[int, str]] = {
    "invalid_plate": (400, "That isn't a valid DASCH plate ID (expected something like b02312)."),
    "no_photo": (404, "This plate has no photograph to show."),
    "no_calibrated_fits": (404, "This plate's scan has no astrometric calibration, so it can't be placed on the sky."),
    "fits_no_wcs": (422, "This plate's scan has no astrometric calibration, so it can't be placed on the sky."),
    "no_placement": (422, "We couldn't work out where this plate's photograph belongs on the sky."),
    "internal_error": (500, "Something went wrong while placing this plate. Please try again later."),
}


class PlateError(Exception):
    """A failure with a reason code from ERROR_MESSAGES. detail is for logs only."""

    def __init__(self, reason: str, detail: str = "") -> None:
        super().__init__(detail or reason)
        self.reason = reason
        self.status, self.message = ERROR_MESSAGES[reason]

WEBCLIENT_URL = "https://www.worldwidetelescope.org/webclient/"
CREDITS = "DASCH / Harvard College Observatory"
CREDITS_URL = "https://dasch.cfa.harvard.edu/"

s3 = boto3.client("s3", region_name="us-east-1")


# --- Lambda entry point -------------------------------------------------------

def lambda_handler(event: dict[str, Any], context: Any) -> dict[str, Any]:
    params = event.get("queryStringParameters") or {}
    plate_id = str(params.get("plate", "")).strip().lower()
    output = params.get("format", "redirect")  # redirect | wtml | json

    if not PLATE_ID_RE.match(plate_id):
        return _error_response(output, plate_id, PlateError("invalid_plate", f"plate={plate_id!r}"))

    try:
        result = load_saved_result(plate_id)
        if result is None:
            LOG.info("Solving %s", plate_id)
            result = solve_plate(plate_id)
            save_result(plate_id, result)
        else:
            LOG.info("Using saved result for %s", plate_id)
        wwt_url = build_wwt_link(event, plate_id)
        if output != "wtml" and wwt_url is None:
            raise PlateError("internal_error", "can't work out this function's own URL to build the WWT link")
        wtml = build_wtml(plate_id, result)
    except PlateError as exc:
        LOG.warning("%s: %s (%s)", plate_id, exc.reason, exc)
        return _error_response(output, plate_id, exc)
    except Exception as exc:
        LOG.exception("Unexpected error for %s", plate_id)
        return _error_response(output, plate_id, PlateError("internal_error", repr(exc)))

    if output == "wtml":
        # What the WWT webclient fetches. CORS header so worldwidetelescope.org may read it.
        return {
            "statusCode": 200,
            "headers": {"Content-Type": "text/xml", "Access-Control-Allow-Origin": "*"},
            "body": wtml,
        }
    if output == "json":
        return _json(200, {
            "ok": True,
            "plate": plate_id,
            "method": result.get("method", "solved"),  # results saved before Dec 2026 have no method
            "wwt_url": wwt_url,
            "wtml": wtml,
            "result": result,
        })
    return {"statusCode": 302, "headers": {"Location": wwt_url}, "body": ""}


def _json(status: int, body: dict[str, Any]) -> dict[str, Any]:
    return {
        "statusCode": status,
        "headers": {"Content-Type": "application/json", "Access-Control-Allow-Origin": CORS_ALLOW_ORIGIN},
        "body": json.dumps(body),
    }


def _error_response(output: str, plate_id: str, exc: PlateError) -> dict[str, Any]:
    if output == "json":
        return _json(exc.status, {"ok": False, "plate": plate_id, "reason": exc.reason, "message": exc.message})
    if output == "wtml":
        return {
            "statusCode": exc.status,
            "headers": {"Content-Type": "text/plain", "Access-Control-Allow-Origin": "*"},
            "body": exc.message,
        }
    # A plain link was followed: show a small readable page.
    title = f"DASCH plate {plate_id}" if PLATE_ID_RE.match(plate_id) else "DASCH plate"
    page = f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>{html.escape(title)}</title>
<meta name="viewport" content="width=device-width, initial-scale=1">
<style>body{{font-family:system-ui,sans-serif;max-width:36rem;margin:4rem auto;padding:0 1rem;line-height:1.5;color:#222;background:#fff}}
h1{{font-size:1.25rem}} .code{{color:#777;font-size:.85rem}}</style></head>
<body><h1>{html.escape(title)} can't be shown in WorldWide Telescope</h1>
<p>{html.escape(exc.message)}</p>
<p class="code">Reason code: {html.escape(exc.reason)}</p></body></html>"""
    return {"statusCode": exc.status, "headers": {"Content-Type": "text/html; charset=utf-8"}, "body": page}


# --- S3 ----------------------------------------------------------------------

def _result_key(plate_id: str) -> str:
    return f"{RESULTS_PREFIX}{plate_id}.json"


def _photo_key(plate_id: str) -> str:
    return f"plates/{plate_id}/{plate_id}_pphoto_all.jpg"


def load_saved_result(plate_id: str) -> dict[str, Any] | None:
    """Return the saved solution, or None if there isn't one (or it can't be read)."""
    try:
        obj = s3.get_object(Bucket=RESULTS_BUCKET, Key=_result_key(plate_id))
    except s3.exceptions.NoSuchKey:
        return None
    except ClientError as exc:
        # Usually a permissions problem; solving still works, so don't fail the click.
        LOG.warning("Could not read saved result for %s: %s", plate_id, exc)
        return None
    return json.loads(obj["Body"].read())


def save_result(plate_id: str, result: dict[str, Any]) -> None:
    """Save the solution so later clicks skip solving. A failure only logs a warning."""
    try:
        s3.put_object(
            Bucket=RESULTS_BUCKET,
            Key=_result_key(plate_id),
            Body=json.dumps(result, indent=2).encode(),
            ContentType="application/json",
        )
    except ClientError as exc:
        LOG.warning("Could not save result for %s: %s", plate_id, exc)


def write_review(kind: str, plate_id: str, record: dict[str, Any]) -> None:
    """Save a plate for review: kind is "approximate" or "failed". A failure only logs a warning."""
    record = {"plate_id": plate_id, "time": datetime.now(timezone.utc).isoformat(timespec="seconds"), **record}
    try:
        s3.put_object(
            Bucket=RESULTS_BUCKET,
            Key=f"{RESULTS_PREFIX}review/{kind}/{plate_id}.json",
            Body=json.dumps(record, indent=2, default=str).encode(),
            ContentType="application/json",
        )
    except ClientError as exc:
        LOG.warning("Could not save review record for %s: %s", plate_id, exc)


def read_plate_photo(plate_id: str) -> Image.Image:
    try:
        data = s3.get_object(Bucket=PLATES_BUCKET, Key=_photo_key(plate_id))["Body"].read()
    except s3.exceptions.NoSuchKey:
        raise PlateError("no_photo", f"not in S3: {_photo_key(plate_id)}") from None
    with Image.open(io.BytesIO(data)) as opened:
        # Browsers/WWT rotate a displayed image by its EXIF orientation tag; PIL
        # doesn't. Normalize so we solve the orientation that will be shown.
        return ImageOps.exif_transpose(opened).convert("L")


def read_plate_fits(plate_id: str) -> tuple[WCS, np.ndarray, str]:
    """Return (wcs, image, S3 key) from the plate's binning-16 FITS mosaic (.fit.fz).

    Only mosaics named ...ww.fit.fz are used; mosaics without an astrometric
    calibration don't have that ending.
    """
    prefix = f"plates/{plate_id}/{plate_id}_mosaic_"
    listing = s3.list_objects_v2(Bucket=PLATES_BUCKET, Prefix=prefix)
    keys = [o["Key"] for o in listing.get("Contents", []) if o["Key"].endswith("ww.fit.fz")]
    if not keys:
        raise PlateError("no_calibrated_fits", f"no ...ww.fit.fz mosaic under {prefix}")

    key = sorted(keys)[0]
    data = s3.get_object(Bucket=PLATES_BUCKET, Key=key)["Body"].read()
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", category=FITSFixedWarning)
        with fits.open(io.BytesIO(data)) as hdul:
            # .fz files keep the image in a compressed extension, not HDU 0.
            hdu = next(h for h in hdul if h.data is not None and h.data.ndim == 2)
            return WCS(hdu.header), np.array(hdu.data, dtype=np.float32), key


def fits_rotation_tag(fits_name: str) -> str:
    """The r90 / r180 / r270 tag in a mosaic file name; "r0" if there is none."""
    m = re.search(r"_16(r\d+)?ww\.fit", fits_name)
    if m is None:
        return "unknown"
    return m.group(1) or "r0"


# --- Alignment (from src/dasch_sky_mosaic/wcs_solve.py) -----------------------

def _normalize_image(img: np.ndarray) -> np.ndarray:
    p1, p99 = np.percentile(img, (1.0, 99.0))
    if p99 <= p1:
        return img.astype(np.float32) * 0
    img = img.clip(p1, p99)
    return ((img - p1) / (p99 - p1)).astype(np.float32)


def _astroalign_worker(src_gray: np.ndarray, fits_norm: np.ndarray, settings: dict[str, Any], conn: Any) -> None:
    import astroalign as aa

    try:
        transform, (src_pts, _) = aa.find_transform(src_gray, fits_norm, **settings)
        conn.send(("ok", transform.params, float(transform.scale), float(transform.rotation), len(src_pts)))
    except Exception as exc:
        conn.send(("error", str(exc)))
    finally:
        conn.close()


def _find_transform(
    plate_img: Image.Image, fits_norm: np.ndarray, settings: dict[str, Any], timeout_s: float
) -> dict[str, Any]:
    """Match stars between the photo and the FITS, giving up after timeout_s.

    Returns {"outcome": "ok", "params", "scale", "rotation", "matches"} or
    {"outcome": "timeout"} or {"outcome": "error", "message"}.

    Runs in a child process so a hopeless attempt can be killed. Lambda has no
    shared memory, so this uses a Pipe, not a Queue; fork (Linux) lets the child
    reuse already-loaded modules.
    """
    # Photos have dark stars on a light background; invert to match the FITS.
    src_gray = 1.0 - _normalize_image(np.array(plate_img, dtype=np.float32))

    method = "fork" if "fork" in mp.get_all_start_methods() else "spawn"  # spawn: Windows testing
    ctx = mp.get_context(method)
    recv_end, send_end = ctx.Pipe(duplex=False)
    proc = ctx.Process(target=_astroalign_worker, args=(src_gray, fits_norm, settings, send_end))
    proc.start()
    send_end.close()

    got_result = recv_end.poll(timeout_s)
    if not got_result:
        LOG.info("Astroalign timed out after %.1fs", timeout_s)
        proc.terminate()
        proc.join()
        return {"outcome": "timeout"}
    try:
        status, *payload = recv_end.recv()
    except EOFError:
        status, payload = "error", ["worker exited without a result"]
    proc.join()

    if status == "error":
        LOG.info("Astroalign failed: %s", payload[0])
        return {"outcome": "error", "message": payload[0]}
    params, scale, rotation, n = payload
    LOG.info("Astroalign: matches=%d scale=%.5f rot_deg=%.3f", n, scale, np.degrees(rotation))
    return {"outcome": "ok", "params": np.asarray(params), "scale": scale, "rotation": rotation, "matches": n}


def _cover_resize(img: Image.Image, target_w: int, target_h: int) -> tuple[Image.Image, float]:
    """Scale img so it covers (target_w, target_h); return (resized, scale)."""
    w, h = img.size
    scale = max(target_w / max(1, w), target_h / max(1, h))
    resized = img.resize(
        (max(1, int(round(w * scale))), max(1, int(round(h * scale)))),
        resample=Image.Resampling.BICUBIC,
    )
    return resized, float(scale)


def _compose_wcs_from_affine(reference_wcs: WCS, affine_a: np.ndarray, affine_t: np.ndarray) -> dict[str, Any]:
    """Turn a photo->FITS pixel transform plus the FITS WCS into a WCS header for the photo."""
    if reference_wcs.wcs.has_cd():
        ref_cd = np.array(reference_wcs.wcs.cd, dtype=np.float64)
    else:
        ref_cd = np.array(reference_wcs.wcs.get_pc(), dtype=np.float64) @ np.diag(reference_wcs.wcs.cdelt)

    ones = np.ones(2)
    cd_src = ref_cd @ affine_a
    b = affine_t + ones - affine_a @ ones
    crpix_src = np.linalg.solve(affine_a, np.array(reference_wcs.wcs.crpix, dtype=np.float64) - b)

    header = reference_wcs.to_header(relax=True)
    for key in list(header.keys()):
        if key.startswith(("PC", "CD")) or key in ("CDELT1", "CDELT2"):
            del header[key]
    header["CRPIX1"], header["CRPIX2"] = float(crpix_src[0]), float(crpix_src[1])
    header["CD1_1"], header["CD1_2"] = float(cd_src[0, 0]), float(cd_src[0, 1])
    header["CD2_1"], header["CD2_2"] = float(cd_src[1, 0]), float(cd_src[1, 1])
    return dict(header)


_FLIP = np.array([[-1.0, 0.0], [0.0, 1.0]])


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


def solve_plate(plate_id: str) -> dict[str, Any]:
    """Return the plate JPG's WCS: from star matching if possible, else approximate."""
    photo = read_plate_photo(plate_id)
    reference_wcs, fits_data, fits_key = read_plate_fits(plate_id)
    if not reference_wcs.has_celestial:
        raise PlateError("fits_no_wcs", f"{fits_key} has no celestial WCS")
    target_h, target_w = fits_data.shape
    fits_norm = _normalize_image(fits_data)
    src_w, src_h = photo.size

    # Resize/crop the photo to roughly the FITS size so star patterns line up.
    resized, resize_scale = _cover_resize(photo, target_w, target_h)
    x0 = max(0, min((resized.width - target_w) // 2, resized.width - target_w))
    y0 = max(0, min((resized.height - target_h) // 2, resized.height - target_h))
    match_img = resized.crop((x0, y0, x0 + target_w, y0 + target_h))

    flipped_img = match_img.transpose(Image.Transpose.FLIP_LEFT_RIGHT)
    attempts: list[dict[str, Any]] = []
    for step, flipped, changes, timeout_s in SOLVE_LADDER:
        settings = {**ASTROALIGN_DEFAULTS, **changes}
        LOG.info("Step %s: %s, %.0fs limit", step, settings, timeout_s)
        t0 = time.perf_counter()
        t = _find_transform(flipped_img if flipped else match_img, fits_norm, settings, timeout_s)
        attempts.append({
            "step": step, "settings": settings, "time_limit_s": timeout_s,
            "outcome": t["outcome"], "elapsed_s": round(time.perf_counter() - t0, 2),
            **({"message": t["message"]} if "message" in t else {}),
        })
        if t["outcome"] != "ok":
            continue

        # Pixel map from original photo -> the resized/cropped (and maybe mirrored) image.
        label = "source_mirror" if flipped else "source"
        if flipped:
            base_a = np.array([[-1.0, 0.0], [0.0, 1.0]]) * resize_scale
            base_t = np.array([target_w - 1.0 + x0, -y0])
        else:
            base_a = np.eye(2) * resize_scale
            base_t = np.array([-x0, -y0], dtype=np.float64)

        a, tt = t["params"][:2, :2], t["params"][:2, 2]
        wcs_header = _compose_wcs_from_affine(reference_wcs, a @ base_a, tt + a @ base_t)
        return {
            "plate_id": plate_id,
            "method": "solved",
            "wcs_header": wcs_header,
            "image_width_px": src_w,
            "image_height_px": src_h,
            "alignment_meta": {
                "backend": "astroalign",
                "step": step,
                "settings": settings,
                "parity": label,
                "matches": t["matches"],
                "transform_scale": t["scale"],
                "transform_rotation_deg": float(np.degrees(t["rotation"])),
            },
        }

    # No step matched: estimate the placement instead.
    fits_tag = fits_rotation_tag(fits_key.rsplit("/", 1)[-1])
    review = {
        "photo_w": src_w, "photo_h": src_h, "fits_w": target_w, "fits_h": target_h,
        "fits_key": fits_key, "fits_tag": fits_tag, "ladder_attempts": attempts,
    }
    try:
        wcs_header, details = approximate_placement(reference_wcs, fits_tag, src_w, src_h, target_w, target_h)
    except ValueError as exc:
        write_review("failed", plate_id, {**review, "reason": str(exc)})
        raise PlateError("no_placement", f"star matching failed and approximate placement failed: {exc}") from None

    LOG.info("Approximate placement for %s: %s", plate_id, details)
    write_review("approximate", plate_id, {**review, "placement": details})
    return {
        "plate_id": plate_id,
        "method": "approximate",
        "wcs_header": wcs_header,
        "image_width_px": src_w,
        "image_height_px": src_h,
        "alignment_meta": {"backend": "approximate", **details, "ladder_attempts": attempts},
    }


# --- WWT link and WTML (WTML structure from src/dasch_sky_mosaic/wtml_gen.py) ---

def _own_url(event: dict[str, Any]) -> str | None:
    """This function's public URL, from the request (absent in console test events)."""
    domain = (event.get("requestContext") or {}).get("domainName")
    return f"https://{domain}/" if domain else None


def build_wwt_link(event: dict[str, Any], plate_id: str) -> str | None:
    """WWT webclient link that loads this plate's WTML from this function."""
    own_url = _own_url(event)
    if own_url is None:
        return None
    wtml_url = f"{own_url}?{urlencode({'plate': plate_id, 'format': 'wtml'})}"
    return f"{WEBCLIENT_URL}?{urlencode({'wtml': wtml_url})}"


def build_wtml(plate_id: str, result: dict[str, Any]) -> str:
    """WTML (a Folder with one Place) showing the plate JPG at its solved (or approximate) position."""
    header = result["wcs_header"]
    width, height = int(result["image_width_px"]), int(result["image_height_px"])
    approximate = result.get("method") == "approximate"
    name = f"DASCH {plate_id}" + (" (approximate position)" if approximate else "")
    description = f"DASCH plate {plate_id}" + (
        ". Approximate position: the photo could not be matched to the stars, so its placement "
        "is estimated from the plate scan's calibration and may be visibly offset."
        if approximate else ""
    )

    # wwt_data_formats does the WCS -> WWT placement maths (scale, rotation, parity).
    placement = WwtImageSet()
    placement.tile_levels = 0
    placement.set_position_from_wcs(header, width=width, height=height)

    deg_per_px = float(placement.base_degrees_per_tile)
    center_ra = float(placement.center_x)
    center_dec = float(placement.center_y)

    image_url = s3.generate_presigned_url(
        "get_object",
        Params={
            "Bucket": PLATES_BUCKET,
            "Key": _photo_key(plate_id),
            # The plate JPGs are stored as binary/octet-stream; tell S3 to serve
            # this one as an image to display, not a file to download.
            "ResponseContentType": "image/jpeg",
            "ResponseContentDisposition": "inline",
        },
        ExpiresIn=IMAGE_URL_EXPIRY_S,
    )

    folder = ET.Element(
        "Folder", {"Name": name, "Group": "Explorer", "Type": "Sky", "Searchable": "True"}
    )
    place = ET.SubElement(
        folder,
        "Place",
        {
            "Name": plate_id + (" (approximate position)" if approximate else ""),
            "DataSetType": "Sky",
            "RA": f"{center_ra / 15.0:.8f}",  # hours
            "Dec": f"{center_dec:.8f}",
            "ZoomLevel": f"{max(width, height) * deg_per_px * 6.0:.6f}",
            "Opacity": "100",
        },
    )
    foreground = ET.SubElement(place, "ForegroundImageSet")
    imageset = ET.SubElement(
        foreground,
        "ImageSet",
        {
            "Generic": "False",
            "DataSetType": "Sky",
            "BandPass": "Visible",
            "Name": name,
            "Url": image_url,  # ElementTree escapes the & characters in the XML
            "TileLevels": "0",
            "BaseTileLevel": "0",
            "BaseDegreesPerTile": f"{deg_per_px:.12f}",
            "FileType": ".jpg",
            "Projection": "SkyImage",
            "BottomsUp": "True" if bool(placement.bottoms_up) else "False",
            "CenterX": f"{center_ra:.8f}",
            "CenterY": f"{center_dec:.8f}",
            "OffsetX": f"{float(placement.offset_x):.8f}",
            "OffsetY": f"{float(placement.offset_y):.8f}",
            "Rotation": f"{float(placement.rotation_deg):.8f}",
            "Sparse": "False",
            "WidthFactor": f"{float(placement.width_factor):.8f}",
            "QuadTreeMap": "",
        },
    )
    ET.SubElement(imageset, "ThumbnailUrl")
    ET.SubElement(imageset, "Credits").text = CREDITS
    ET.SubElement(imageset, "CreditsUrl").text = CREDITS_URL
    ET.SubElement(imageset, "Description").text = description

    return "<?xml version='1.0' encoding='UTF-8'?>\n" + ET.tostring(folder, encoding="unicode")


