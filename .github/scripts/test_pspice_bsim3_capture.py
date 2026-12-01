"""Regression cases for paginated reference capture; no vendor binary needed."""

import copy
import re
import tempfile
import unittest
from pathlib import Path

import capture_pspice_bsim3_witnesses as capture
from generate_pspice_bsim3_witnesses import generate

CASE: capture.CaseShape = {"analysis": "ac", "polarity": "NMOS"}
SCALE = ["1.0000000E+06", "5.0050000E+08", "1.0000000E+09"]


def page(temp: str, columns: list[str], first: int = 1) -> str:
    return (
        f" ****     AC ANALYSIS     TEMPERATURE = {temp} DEG C\r\n"
        "*******************\r\n\r\n"
        "FREQ "
        + " ".join(columns)
        + "\r\n\r\n"
        + "".join(
            f"{coordinate} "
            + " ".join(f"{first + n + i}.0000000E-06" for i in range(len(columns)))
            + "\r\n"
            for n, coordinate in enumerate(SCALE)
        )
        + "\f\r\n"
    )


def source() -> str:
    groups = [
        ["IR(VD)", "II(VD)", "IR(VG)"],
        ["II(VG)"],
        ["IR(VS)", "II(VS)", "IR(VB)"],
        ["II(VB)"],
    ]
    return (
        "".join(
            page(temp, columns, first=1 + offset * 3)
            for temp in capture.TEMPERATURES
            for offset, columns in enumerate(groups)
        )
        + "JOB CONCLUDED\r\n"
    )


class CaptureTests(unittest.TestCase):
    def pages(self) -> list[capture.Table]:
        errors, warnings, versions, information, pages = capture.parse_output(source())
        self.assertEqual((errors, warnings, versions, information), ([], [], [], []))
        self.assertEqual(len(pages), 8)
        return pages

    def test_paginated_columns_are_assembled_without_interpolation(self) -> None:
        tables = capture.assemble(CASE, self.pages())
        self.assertEqual(len(tables), 2)
        for table in tables:
            self.assertEqual(table["columns"], ["FREQ", *capture.ANALYSES["ac"][2]])
            self.assertEqual(len(table["rows"]), 3)
            self.assertEqual(
                table["rows"][0],
                [
                    SCALE[0],
                    "1.0000000E-06",
                    "2.0000000E-06",
                    "3.0000000E-06",
                    "4.0000000E-06",
                    "7.0000000E-06",
                    "8.0000000E-06",
                    "9.0000000E-06",
                    "10.0000000E-06",
                ],
            )

    def test_repeated_headers_can_split_a_grid(self) -> None:
        pages = self.pages()
        split = copy.deepcopy(pages[0])
        split["rows"] = pages[0]["rows"][1:]
        pages[0]["rows"] = pages[0]["rows"][:1]
        pages.insert(1, split)
        self.assertEqual(
            capture.assemble(CASE, pages), capture.assemble(CASE, self.pages())
        )

    def test_missing_empty_duplicate_or_wrong_page_is_rejected(self) -> None:
        for operation in (
            "missing",
            "empty",
            "duplicate",
            "changed-grid",
            "changed-temperature",
            "missing-sample",
            "reordered-sample",
            "duplicate-vector",
        ):
            pages = self.pages()
            match operation:
                case "missing":
                    pages.pop(1)
                case "empty":
                    pages[1]["rows"].clear()
                case "duplicate":
                    pages.insert(1, copy.deepcopy(pages[0]))
                case "changed-grid":
                    pages[1]["rows"][1][0] = "5.0060000E+08"
                case "changed-temperature":
                    pages[1]["temperature_c"] = "28.000"
                case "missing-sample":
                    pages[1]["rows"].pop()
                case "reordered-sample":
                    pages[1]["rows"].reverse()
                case "duplicate-vector":
                    pages[1]["columns"][1] = "IR(VD)"
            with self.subTest(operation=operation), self.assertRaises(ValueError):
                capture.assemble(CASE, pages)

    def test_malformed_numeric_rows_and_partial_errors_are_rejected(self) -> None:
        for broken in (
            source().replace("1.0000000E-06", "NaN", 1),
            source().replace("1.0000000E-06", "1.0000000E-06 2.0000000E-06", 1),
            source().replace("JOB CONCLUDED", "ERROR(ORPSIM-1234): invalid"),
            source().replace("JOB CONCLUDED", ""),
        ):
            with self.assertRaises(ValueError):
                capture.parse_output(broken)

    def test_binary32_printed_coordinates_are_exactly_admitted(self) -> None:
        grid = capture.expected_grid({"analysis": "admission", "polarity": "NMOS"})
        self.assertTrue(capture.matches_printed_grid([str(x) for x in grid], grid))
        axis = [str(x) for x in grid]
        axis[2] = "3.0000001E-01"
        self.assertTrue(capture.matches_printed_grid(axis, grid))
        axis[2] = "3.0000002E-01"
        self.assertFalse(capture.matches_printed_grid(axis, grid))

    def test_echo_binds_both_title_and_actual_executed_cards(self) -> None:
        deck = "Independent reference\nVD D 0 0.1\n.END\n"
        report = "**** reference\n\n Independent reference\n ****     CIRCUIT DESCRIPTION\n***\nVD D 0 0.1\n.END\n"
        capture.require_deck_echo(report, deck)
        for broken in (
            deck.replace("0.1", "0.2"),
            deck.replace("Independent", "Other"),
        ):
            with self.assertRaises(ValueError):
                capture.require_deck_echo(report, broken)

    def test_complete_checked_in_lite_fixture(self) -> None:
        root = Path(__file__).resolve().parents[2]
        fixture = capture.read_fixture(
            root
            / "crates/model-normalize-ngspice/tests/fixtures/pspice-bsim3/lite-17.2.json"
        )
        self.assertEqual(fixture["capture"], "lite-17.2")
        self.assertIn("PSpice 17.2.0", fixture["provenance"])
        with tempfile.TemporaryDirectory(prefix="pspice-fixture-") as directory:
            generated = Path(directory)
            authored = [
                case
                for case in generate(generated)
                if capture.selected(case, fixture["capture"])
            ]
            self.validate_case_inventory(fixture, authored, generated / "decks")
        self.validate_older_selector_pairs(fixture)

    def validate_case_inventory(
        self,
        fixture: capture.Fixture,
        authored: list[capture.DeckCase],
        decks: Path,
    ) -> None:
        self.assertEqual(len(authored), 92)
        cases = fixture["cases"]
        tables = fixture["tables_by_sha256"]
        self.assertEqual(len(cases), len(authored))
        self.assertEqual(len(tables), 22)
        used: set[str] = set()
        restricted = 0
        total_rows = 0
        for case, expected in zip(cases, authored, strict=True):
            with self.subTest(case=case["file"]):
                # Full manifest identity, including geometry and excitation.
                self.assertEqual(
                    dict(case).keys()
                    - {
                        "errors",
                        "warnings",
                        "printed_version",
                        "information",
                        "row_count",
                        "table_sha256",
                        "deck_sha256",
                        "output_sha256",
                        "runner_sha256",
                    },
                    expected.keys(),
                )
                self.assertEqual(dict(case) | dict(expected), dict(case))
                self.assertEqual(
                    case["deck_sha256"],
                    capture.digest((decks / case["file"]).read_bytes()),
                )
                for checksum in (case["output_sha256"], case["runner_sha256"]):
                    self.assertIsNotNone(re.fullmatch(r"[a-f0-9]{64}", checksum))
                denied = case["level"] == 7 and case["selector"] not in (None, "3.1")
                self.assertEqual(bool(case["errors"]), denied)
                key = case["table_sha256"]
                if denied:
                    self.assertTrue(
                        all("ORPSIM-15669" in error for error in case["errors"])
                    )
                    self.assertEqual(case["row_count"], 0)
                    self.assertIsNone(key)
                    restricted += 1
                    continue
                if key is None:
                    self.fail("successful witness lacks numerical table hash")
                values = tables[key]
                self.assertEqual(capture.table_digest(values), key)
                self.assertEqual(capture.assemble(case, values), values)
                rows = sum(len(table["rows"]) for table in values)
                self.assertEqual(case["row_count"], rows)
                total_rows += rows
                used.add(key)
        self.assertEqual(restricted, 24)
        self.assertEqual(total_rows, 1816)
        self.assertEqual(used, set(tables))

    def validate_older_selector_pairs(self, fixture: capture.Fixture) -> None:
        groups: dict[
            tuple[int, str, str, int | None, str | None], list[capture.MeasuredCase]
        ] = {}
        for case in fixture["cases"]:
            if case["errors"]:
                continue
            identity = (
                case["level"],
                case["polarity"],
                case["analysis"],
                case.get("geometry"),
                case.get("excited"),
            )
            groups.setdefault(identity, []).append(case)
        self.assertEqual(len(groups), 22)
        for identity, cases in groups.items():
            with self.subTest(group=identity):
                self.assertEqual(len(cases), 14 if identity[0] == 6 else 2)
                self.assertEqual(len({case["table_sha256"] for case in cases}), 1)

    def test_full_table_rejects_nonfinite_and_malformed_measurements(self) -> None:
        tables = capture.assemble(CASE, self.pages())
        for invalid in (
            "NaN",
            "Inf",
            "1.2",
            "1.0E+309",
            "-1.0E+309",
            "1.0E+999999999999999999999",
        ):
            broken = copy.deepcopy(tables)
            broken[0]["rows"][0][1] = invalid
            with (
                self.subTest(value=invalid),
                self.assertRaises((ValueError, ArithmeticError)),
            ):
                capture.assemble(CASE, broken)


if __name__ == "__main__":
    unittest.main()
