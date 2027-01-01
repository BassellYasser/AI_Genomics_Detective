import os
import sys
import unittest
from unittest import mock

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import requests
from modules.validators import normalize_variation_id, ValidationError
from modules.clinvar_api import (fetch_clinvar_summary, NetworkProblem, RateLimited, ApiProblem)
from modules.variant_parser import parse_summary, ParseError
from modules.report_builder import build_report, NOT_PROVIDED

SAMPLE = {"result": {"uids": ["123"], "123": {
    "uid": "123", "accession": "VCV000000123", "title": "NM_000000.1(GENE):c.1A>G (p.Met1Val)",
    "genes": [{"symbol": "GENE", "geneid": "1"}],
    "protein_change": "M1V",
    "molecular_consequence_list": ["missense variant"],
    "variation_set": [{"variant_type": "single nucleotide variant"}],
    "supporting_submissions": {"scv": ["SCV000001"], "rcv": ["RCV000001"]},
    "germline_classification": {
        "description": "Conflicting classifications of pathogenicity",
        "review_status": "criteria provided, conflicting classifications",
        "last_evaluated": "2024/01/01 00:00",
        "trait_set": [{"trait_name": "Some condition"}]}}}}


def fake_response(status=200, payload=None):
    r = mock.Mock()
    r.status_code = status
    r.url = "https://example"
    r.json.return_value = payload if payload is not None else SAMPLE
    return r


class TestValidators(unittest.TestCase):
    def test_valid(self):
        self.assertEqual(normalize_variation_id(" 17662 "), "17662")

    def test_empty(self):
        for v in (None, "", "   "):
            with self.assertRaises(ValidationError):
                normalize_variation_id(v)

    def test_malformed(self):
        for v in ("abc", "12a", "-5", "1.5", "0", "9" * 20):
            with self.assertRaises(ValidationError):
                normalize_variation_id(v)


class TestParser(unittest.TestCase):
    def test_full_record(self):
        rec = parse_summary(SAMPLE, "123", "2026-01-01T00:00:00+00:00")
        self.assertEqual(rec.gene_symbols, ["GENE"])
        self.assertEqual(rec.conditions, ["Some condition"])
        self.assertIn("Conflicting", rec.clinical_significance)
        self.assertEqual(len(rec.accessions), 2)

    def test_missing_fields_not_fabricated(self):
        rec = parse_summary({"result": {"uids": ["5"], "5": {"uid": "5"}}}, "5", "t")
        self.assertIsNone(rec.clinical_significance)
        self.assertEqual(rec.conditions, [])
        report = build_report(rec)
        self.assertEqual(report["clinical"]["Review status"], NOT_PROVIDED)

    def test_conflict_flagged(self):
        rec = parse_summary(SAMPLE, "123", "t")
        notes = " ".join(build_report(rec)["limitations"])
        self.assertIn("متعارضة", notes)

    def test_unknown_id(self):
        raw = {"result": {"uids": ["9"], "9": {"uid": "9", "error": "cannot get document summary"}}}
        with self.assertRaises(ParseError):
            parse_summary(raw, "9", "t")

    def test_bad_shape(self):
        with self.assertRaises(ParseError):
            parse_summary({"oops": 1}, "1", "t")


class TestApi(unittest.TestCase):
    def test_success(self):
        s = mock.Mock(); s.get.return_value = fake_response()
        out = fetch_clinvar_summary("123", session=s)
        self.assertIn("retrieved_at", out)

    def test_timeout(self):
        s = mock.Mock(); s.get.side_effect = requests.exceptions.Timeout()
        with self.assertRaises(NetworkProblem):
            fetch_clinvar_summary("123", session=s)

    def test_connection_error(self):
        s = mock.Mock(); s.get.side_effect = requests.exceptions.ConnectionError()
        with self.assertRaises(NetworkProblem):
            fetch_clinvar_summary("123", session=s)

    def test_rate_limit(self):
        s = mock.Mock(); s.get.return_value = fake_response(429)
        with self.assertRaises(RateLimited):
            fetch_clinvar_summary("123", session=s)

    def test_server_error(self):
        s = mock.Mock(); s.get.return_value = fake_response(500)
        with self.assertRaises(ApiProblem):
            fetch_clinvar_summary("123", session=s)

    def test_bad_json(self):
        r = fake_response(); r.json.side_effect = ValueError()
        s = mock.Mock(); s.get.return_value = r
        with self.assertRaises(ApiProblem):
            fetch_clinvar_summary("123", session=s)


if __name__ == "__main__":
    unittest.main()
