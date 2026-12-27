"""Offline tests for request persistence."""
import json
import pickle
import tempfile
import unittest
from pathlib import Path

from obspy import UTCDateTime
from obspy.core import AttribDict

from fetchtool.BaseBuilder import BadParameter, BaseBuilder, Status


class RequestFiles(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "request.json"
        t = UTCDateTime(ns=1700000000123456789)
        pick = AttribDict(phase="SKS", time=t, slowness=5.0,
                          others=[AttribDict(phase="SKKS", time=t + 15, others=None)])
        self.line = (t - 30, t + 60, "XX", "TEST",
                     [("", "BHZ", 0., -90.), ("", "BHE", 90., 0.)],
                     AttribDict(stationId="XX.TEST"),
                     AttribDict(eventId="231114_215640", time=t - 1000), pick)
        self.request = {"STATUS": Status(), "XX.TEST": [self.line]}
        self.request["STATUS"].comment = "批准"

    def test_json_is_readable_and_preserves_request_types_and_times(self):
        BaseBuilder.save_request(self.path, self.request)
        raw = json.loads(self.path.read_text(encoding="utf-8"))
        self.assertEqual(raw["XX.TEST"][0][7]["time"], "2023-11-14T22:13:20.123456789Z")
        result = BaseBuilder.load_request(self.path)
        self.assertIsInstance(result["STATUS"], Status)
        self.assertEqual(result["STATUS"].comment, "批准")
        line, = result["XX.TEST"]
        self.assertIsInstance(line, tuple)
        self.assertEqual(line[4], self.line[4])
        self.assertEqual(line[5].stationId, "XX.TEST")
        self.assertEqual(line[6].time.ns, self.line[6].time.ns)
        self.assertEqual(line[7].time.ns, 1700000000123456789)
        self.assertEqual(line[7].others[0].time.ns, 1700000015123456789)
        self.assertEqual(line[0].ns, 1699999970123456789)
        self.assertEqual(line[1].ns, 1700000060123456789)
        BaseBuilder.filter_channels(result, "E")
        self.assertEqual(result["XX.TEST"][0][4], [("", "BHE", 90., 0.)])

    def test_read_prototype_without_other_picks(self):
        self.path.write_text(json.dumps({
            "STATUS": {"level": "saved", "comment": None},
            "240101_000000": [["2024-01-01T00:00:00", "2024-01-01T00:01:00",
                               "XX", "A", [["00", "BHZ", 0, -90]], {},
                               {"time": "2024-01-01T00:00:00"},
                               {"time": "2024-01-01T00:00:15.500000", "phase": "P"}]]
        }), encoding="utf-8")
        result = BaseBuilder.load_request(self.path)
        self.assertEqual(result["STATUS"].level, "saved")
        pick = result["240101_000000"][0][7]
        self.assertEqual(pick.time, UTCDateTime(2024, 1, 1, 0, 0, 15, 500000))
        self.assertEqual(pick.others, [])

    def test_explicit_format_and_overwrite(self):
        path = self.path.with_suffix(".rq")
        BaseBuilder.save_request(path, self.request, file_format="json")
        with self.assertRaisesRegex(Exception, "overwrite"):
            BaseBuilder.save_request(path, {}, file_format="json")
        self.assertEqual(BaseBuilder.reqlen(BaseBuilder.load_request(path, "json")), 1)
        BaseBuilder.save_request(path, {}, True, "json")
        self.assertEqual(BaseBuilder.load_request(path, "json"), {})

    def test_legacy_pickle_and_no_pickle_fallback_for_json(self):
        path = self.path.with_suffix(".rq")
        BaseBuilder.save_request(path, self.request)
        self.assertEqual(pickle.loads(path.read_bytes())["XX.TEST"][0], self.line)
        self.assertEqual(BaseBuilder.load_request(path)["XX.TEST"][0], self.line)
        self.path.write_bytes(path.read_bytes())
        with self.assertRaises(ValueError):
            BaseBuilder.load_request(self.path)

    def test_bad_format_or_unserializable_value_does_not_truncate(self):
        self.path.write_text("original", encoding="utf-8")
        with self.assertRaises(BadParameter):
            BaseBuilder.save_request(self.path, {}, True, "yaml")
        with self.assertRaises(TypeError):
            BaseBuilder.save_request(self.path, {"invalid": object()}, True)
        self.assertEqual(self.path.read_text(encoding="utf-8"), "original")
