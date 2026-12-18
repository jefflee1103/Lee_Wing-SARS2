"""Tests for the candidate spots found once (`detection.find_candidates`, `steps.find_candidates`)
and given to spot detection, so that several thresholds can be tried on one channel."""

import numpy as np
import pytest

from bigfish_pypeline import detection, io, steps
from bigfish_pypeline.config import new_config, update_channel
from conftest import CROP_NAME, FISH_CHANNEL, TEST_DATA


@pytest.fixture(scope="module")
def crop_channel():
    config = new_config("ZCYX", {"yx": 65, "z": 200},
                        [{"index": FISH_CHANNEL, "name": "jim-exon", "ex": 570, "em": 610, "assay_type": "smFISH"}])
    channel = config.channel(FISH_CHANNEL)
    image = io.read_channel(TEST_DATA / f"{CROP_NAME}.tif", "ZCYX", FISH_CHANNEL)
    radius = steps.spot_radius(config, channel)
    filtered = steps.filter_image(config, channel, image, radius["spot_radius_px"])
    return config, filtered["rna_log"], radius["spot_radius_px"]


def assert_same_detection(found, expected):
    assert set(found) == set(expected)
    np.testing.assert_array_equal(found["spots"], expected["spots"])
    for name in ("threshold", "auto_threshold", "warning"):
        assert found[name] == expected[name], name
    for name in ("elbow_thresholds", "elbow_counts"):
        if expected[name] is None:
            assert found[name] is None
        else:
            np.testing.assert_array_equal(found[name], expected[name])


THRESHOLDS = [
    {"mode": "auto"},
    {"mode": "auto", "lower_limit": 20},
    {"mode": "manual", "value": 8},
    {"mode": "manual", "value": 12.5},
    {"mode": "manual", "value": 30},
]


@pytest.mark.parametrize("threshold", THRESHOLDS)
@pytest.mark.parametrize("elbow", [True, False])
def test_the_spots_are_those_found_without_candidates(crop_channel, threshold, elbow):
    config, rna_log, radius = crop_channel
    config = update_channel(config, FISH_CHANNEL, {"threshold": threshold})
    channel = config.channel(FISH_CHANNEL)
    candidates = steps.find_candidates(config, channel, rna_log, radius)
    expected = steps.detect(config, channel, rna_log, radius, elbow=elbow)
    found = steps.detect(config, channel, rna_log, radius, elbow=elbow, candidates=candidates)
    assert_same_detection(found, expected)


def test_calibrated_mode_with_candidates(crop_channel):
    config, rna_log, radius = crop_channel
    config = update_channel(config, FISH_CHANNEL, {"threshold": {"mode": "calibrated", "calibration_filter": "x"}})
    config = config.with_resolved(["a.tif"], {FISH_CHANNEL: 14.0})
    channel = config.channel(FISH_CHANNEL)
    candidates = steps.find_candidates(config, channel, rna_log, radius)
    assert_same_detection(
        steps.detect(config, channel, rna_log, radius, elbow=True, candidates=candidates),
        steps.detect(config, channel, rna_log, radius, elbow=True),
    )


def test_one_set_of_candidates_serves_every_threshold(crop_channel):
    config, rna_log, radius = crop_channel
    channel = config.channel(FISH_CHANNEL)
    candidates = steps.find_candidates(config, channel, rna_log, radius)
    kept = candidates["local_maxima"].copy()
    for value in (5, 12, 25):
        manual = update_channel(config, FISH_CHANNEL, {"threshold": {"mode": "manual", "value": value}})
        found = steps.detect(manual, manual.channel(FISH_CHANNEL), rna_log, radius, candidates=candidates)
        expected = steps.detect(manual, manual.channel(FISH_CHANNEL), rna_log, radius)
        np.testing.assert_array_equal(found["spots"], expected["spots"])
    np.testing.assert_array_equal(candidates["local_maxima"], kept)  # left as they were


def test_the_candidates_hold_the_automatic_threshold(crop_channel):
    config, rna_log, radius = crop_channel
    candidates = steps.find_candidates(config, config.channel(FISH_CHANNEL), rna_log, radius)
    assert candidates["local_maxima"].shape == rna_log.shape
    assert candidates["elbow_problem"] is None
    assert candidates["elbow_values"][2] == pytest.approx(12.0)


def test_candidates_of_another_picture_are_refused(crop_channel):
    config, rna_log, radius = crop_channel
    candidates = steps.find_candidates(config, config.channel(FISH_CHANNEL), rna_log[:5], radius)
    with pytest.raises(ValueError, match="Find them again"):
        steps.detect(config, config.channel(FISH_CHANNEL), rna_log, radius, candidates=candidates)


def test_a_blank_picture_finds_no_threshold_either_way():
    rna_log = np.zeros((3, 40, 40), dtype=np.uint16)
    radius = (1.0, 1.5, 1.5)
    candidates = detection.find_candidates(rna_log, radius)
    expected = detection.detect_spots(rna_log, radius, "auto")
    found = detection.detect_spots(rna_log, radius, "auto", candidates=candidates)
    assert_same_detection(found, expected)
    assert found["threshold"] is None and len(found["spots"]) == 0


def test_elbow_values_that_cannot_be_found(monkeypatch):
    """When the elbow values fail, automatic mode fails as without candidates, and a manual
    threshold still finds its spots with an empty elbow plot."""
    rna_log = np.random.default_rng(0).integers(0, 50, (2, 30, 30)).astype(np.uint16)
    radius = (1.0, 1.5, 1.5)

    def fails(*args):
        raise RuntimeError("no elbow")

    monkeypatch.setattr(detection, "get_elbow_values", fails)
    candidates = detection.find_candidates(rna_log, radius)
    assert candidates["elbow_values"] is None
    assert isinstance(candidates["elbow_problem"], RuntimeError)
    with pytest.raises(RuntimeError, match="no elbow"):
        detection.detect_spots(rna_log, radius, "auto", candidates=candidates)
    found = detection.detect_spots(rna_log, radius, "manual", threshold=20, candidates=candidates)
    expected = detection.detect_spots(rna_log, radius, "manual", threshold=20)
    assert_same_detection(found, expected)
    assert len(found["elbow_thresholds"]) == 0


@pytest.mark.parametrize("threshold", [0, 5, 12, 12.5, 30, 500])
def test_the_count_is_an_upper_limit_of_the_spots(crop_channel, threshold):
    config, rna_log, radius = crop_channel
    candidates = steps.find_candidates(config, config.channel(FISH_CHANNEL), rna_log, radius)
    count = steps.count_candidates(candidates, threshold)
    assert count == int((rna_log[candidates["local_maxima"]] > threshold).sum())
    manual = update_channel(config, FISH_CHANNEL, {"threshold": {"mode": "manual", "value": threshold}})
    spots = steps.detect(manual, manual.channel(FISH_CHANNEL), rna_log, radius, candidates=candidates)["spots"]
    assert count >= len(spots)
    assert count <= 2 * len(spots) + 5  # touching maxima count once as a spot


def test_the_count_on_the_crop():
    rna_log = np.zeros((1, 9, 9), dtype=np.uint16)
    rna_log[0, 2, 2], rna_log[0, 6, 6] = 10, 20
    candidates = detection.find_candidates(rna_log, (1.0, 1.0, 1.0))
    assert [detection.count_candidates(candidates, value) for value in (0, 9.5, 10, 19, 20)] == [2, 2, 1, 1, 0]
