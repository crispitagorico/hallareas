import json
import subprocess
import sys
import unittest

import logos_driver as ld


class TestLogosDriver(unittest.TestCase):
    def test_area_jacobi(self):
        lhs = [
            "sum",
            ["area", ["area", 1, 2], 3],
            ["area", ["area", 2, 3], 1],
            ["area", ["area", 3, 1], 2],
        ]
        rhs = [
            "scale",
            -1,
            [
                "sum",
                ["shuffle", 1, ["area", 2, 3]],
                ["shuffle", 2, ["area", 3, 1]],
                ["shuffle", 3, ["area", 1, 2]],
            ],
        ]
        out = ld.dispatch("evaluate", {"expr": ["sum", lhs, ["scale", -1, rhs]]})
        self.assertEqual(out["element"], {})

    def test_hall_areas_and_integrals(self):
        areas = ld.dispatch("hall_areas", {"d": 2, "m": 3, "level": 3})["items"]
        area_by_foliage = {item["foliage"]: item["element"] for item in areas}
        self.assertEqual(area_by_foliage["122"], {"122": "2", "212": "-2"})

        integrals = ld.dispatch("hall_integrals", {"d": 2, "m": 3, "level": 3})["items"]
        integral_by_foliage = {item["foliage"]: item["element"] for item in integrals}
        self.assertEqual(integral_by_foliage["122"], {"122": "2"})

    def test_exact_in_terms_of(self):
        out = ld.dispatch(
            "in_terms_of",
            {"target": "12-21", "generators": [{"12": "1"}, {"21": "1"}]},
        )
        self.assertEqual(out["status"], "ok")
        self.assertEqual(out["coefficients"], ["1", "-1"])

    def test_not_in_span(self):
        out = ld.dispatch("in_terms_of", {"target": "12", "generators": ["21"]})
        self.assertEqual(out["status"], "not_in_span")

    def test_factor_hall(self):
        out = ld.dispatch("factor_hall", {"word": "1122", "d": 2})
        self.assertEqual([item["foliage"] for item in out["factors"]], ["1122"])

        out = ld.dispatch("factor_hall", {"word": "2121", "d": 2})
        self.assertEqual([item["foliage"] for item in out["factors"]], ["2", "12", "1"])

    def test_gram_rank(self):
        out = ld.dispatch("gram_rank", {"exprs": ["12", "21", "12-21"]})
        self.assertEqual(out["rank"], 2)
        self.assertEqual(out["gram_rank"], 2)

    def test_nullspace(self):
        out = ld.dispatch("nullspace", {"exprs": ["12", "21", "12-21"]})
        self.assertEqual(out["rank"], 2)
        self.assertEqual(out["nullity"], 1)
        self.assertEqual(out["vectors"], [["-1", "1", "1"]])

    def test_x_hall_data(self):
        out = ld.dispatch("x_hall_data", {"depth": 4})
        self.assertEqual([item["foliage"] for item in out["x_alphabet"]], ["1", "12", "122"])
        self.assertEqual(out["count"], 7)

    def test_x_pairwise_rank(self):
        out = ld.dispatch("x_pairwise_rank", {"depth": 4, "include_matrix": True})
        self.assertTrue(out["hall_integrals_x"]["full_rank"])
        self.assertTrue(out["hall_area_integrals_x"]["full_rank"])
        self.assertEqual(out["hall_integrals_x"]["rank"], 7)
        self.assertEqual(out["hall_area_integrals_x"]["rank"], 7)
        self.assertEqual(out["hall_integrals_x"]["matrix"][1][1], "1")
        self.assertEqual(out["hall_area_integrals_x"]["matrix"][1][1], "2")

    def test_shuffle_polynomial_basis(self):
        out = ld.dispatch(
            "shuffle_polynomial_basis",
            {"d": 2, "m": 3, "level": 3, "generators": "hall_areas"},
        )
        self.assertEqual(out["count"], 8)
        factors = [[factor["foliage"] for factor in item["factors"]] for item in out["items"]]
        self.assertIn(["1", "2", "2"], factors)
        self.assertIn(["122"], factors)

    def test_factor_polynomial(self):
        out = ld.dispatch(
            "factor_polynomial",
            {"target": "212", "d": 2, "m": 3, "order": "lyndon", "generators": "hall_areas"},
        )
        self.assertEqual(out["status"], "ok")
        terms = {
            tuple(factor["foliage"] for factor in term["monomial"]["factors"]): term["coeff"]
            for term in out["terms"]
        }
        self.assertEqual(terms[("1", "2", "2")], "1/6")
        self.assertEqual(terms[("2", "12")], "1/6")
        self.assertEqual(terms[("122",)], "-1/3")

    def test_cli(self):
        proc = subprocess.run(
            [
                sys.executable,
                "-m",
                "logos_driver",
                "evaluate",
                "--json",
                json.dumps({"expr": ["area", 1, 2]}),
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertEqual(json.loads(proc.stdout), {"element": {"12": "1", "21": "-1"}})


if __name__ == "__main__":
    unittest.main()
