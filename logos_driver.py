"""Stable JSON driver for Logos symbolic Hall-area computations.

This module is intentionally narrower than the exploratory notebooks and helper
scripts in this repository.  It exposes exact, machine-readable operations for
agents and avoids the float least-squares coordinate routines used elsewhere.
"""

from __future__ import annotations

import argparse
import json
import sys
from typing import Any

import sympy as sp

import free_lie_algebra as fla
import operators as ops


def _order(name: str):
    normalized = name.replace("-", "_").lower()
    if normalized in {"lyndon", "default"}:
        return fla.lessExpressionLyndon
    if normalized == "nyldon":
        return fla.lessExpressionNyldon
    if normalized in {"standard", "standard_hall"}:
        return fla.lessExpressionStandardHall
    if normalized in {"derived_nyldon", "derived"}:
        return fla.DerivedLess(fla.lessExpressionNyldon)
    raise ValueError(f"unknown Hall order: {name}")


def _basis(d: int, m: int, order: str = "lyndon") -> fla.HallBasis:
    return fla.HallBasis(int(d), int(m), _order(order))


def _tree_to_json(tree: tuple[Any, ...]) -> Any:
    if len(tree) == 1:
        return int(tree[0])
    if len(tree) == 2:
        return [_tree_to_json(tree[0]), _tree_to_json(tree[1])]
    raise ValueError(f"invalid tree: {tree!r}")


def _json_to_tree(value: Any) -> tuple[Any, ...]:
    if isinstance(value, int):
        return (value,)
    if isinstance(value, str) and value.isdigit():
        return (int(value),)
    if isinstance(value, list) and len(value) == 2:
        return (_json_to_tree(value[0]), _json_to_tree(value[1]))
    raise ValueError(f"invalid JSON tree: {value!r}")


def _tree_payload(tree: tuple[Any, ...]) -> dict[str, Any]:
    return {"tree": _tree_to_json(tree), "foliage": fla.foliageFromTree(tree)}


def _sympify_coeff(value: Any) -> sp.Expr:
    return sp.sympify(value)


def _coeff_to_json(value: Any) -> str:
    coeff = sp.simplify(_sympify_coeff(value))
    return sp.sstr(coeff)


def _elt_to_json(elt: fla.Elt) -> dict[str, str]:
    out: dict[str, str] = {}
    for level in elt.data:
        for word, coeff in sorted(level.items(), key=lambda item: item[0].letters):
            simplified = sp.simplify(_sympify_coeff(coeff))
            if simplified != 0:
                out["".join(str(i) for i in word.letters)] = sp.sstr(simplified)
    return out


def _elt_from_json(value: Any) -> fla.Elt:
    if isinstance(value, str):
        return fla.parse(value, sympyCoeffs=True)
    if isinstance(value, dict):
        out = fla.zeroElt
        for word, coeff in value.items():
            out += fla.word2Elt(str(word)) * _sympify_coeff(coeff)
        return out
    raise ValueError("element must be a pretty string or a {word: coeff} map")


def _expr_to_elt(expr: Any) -> fla.Elt:
    if isinstance(expr, (str, dict)):
        return _elt_from_json(expr)
    if isinstance(expr, int):
        return fla.letter2Elt(expr)
    if not isinstance(expr, list) or not expr:
        raise ValueError(f"invalid expression: {expr!r}")
    op = expr[0]
    args = expr[1:]
    if op == "word":
        if len(args) != 1:
            raise ValueError("word expects one argument")
        return fla.word2Elt(str(args[0]))
    if op == "letter":
        if len(args) != 1:
            raise ValueError("letter expects one argument")
        return fla.letter2Elt(int(args[0]))
    if op == "tree_area":
        if len(args) != 1:
            raise ValueError("tree_area expects one tree")
        return ops.areaFromTree(_json_to_tree(args[0]))
    if op == "tree_integral":
        if len(args) != 1:
            raise ValueError("tree_integral expects one tree")
        return ops.lhsFromTree(_json_to_tree(args[0]))
    if op in {"area", "shuffle", "prec", "lie", "concat"}:
        if len(args) != 2:
            raise ValueError(f"{op} expects two arguments")
        left = _expr_to_elt(args[0])
        right = _expr_to_elt(args[1])
        if op == "area":
            return ops.area(left, right)
        if op == "shuffle":
            return fla.shuffleProduct(left, right)
        if op == "prec":
            return fla.leftHalfShuffleProduct(left, right)
        if op == "lie":
            return fla.lieProduct(left, right)
        return fla.concatenationProduct(left, right)
    if op in {"sum", "add"}:
        out = fla.zeroElt
        for arg in args:
            out += _expr_to_elt(arg)
        return out
    if op in {"scale", "mul"}:
        if len(args) != 2:
            raise ValueError("scale expects coeff and expression")
        return _expr_to_elt(args[1]) * _sympify_coeff(args[0])
    raise ValueError(f"unknown expression op: {op}")


def _words_for(elts: list[fla.Elt]) -> list[fla.Word]:
    words: set[fla.Word] = set()
    for elt in elts:
        for level in elt.data:
            words.update(level.keys())
    return sorted(words, key=lambda word: (len(word.letters), word.letters))


def _coeff_vector(elt: fla.Elt, words: list[fla.Word]) -> list[sp.Expr]:
    return [_sympify_coeff(fla.get_coefficient(elt, word)) for word in words]


def _exact_solve(target: fla.Elt, generators: list[fla.Elt]) -> dict[str, Any]:
    if not generators:
        return {"status": "not_in_span", "reason": "no_generators"}
    words = _words_for([target] + generators)
    matrix = sp.Matrix([_coeff_vector(gen, words) for gen in generators]).T
    rhs = sp.Matrix(_coeff_vector(target, words))
    if matrix.rank() != matrix.row_join(rhs).rank():
        return {"status": "not_in_span", "rank": int(matrix.rank())}
    solution, params = matrix.gauss_jordan_solve(rhs)
    if params.rows:
        solution = solution.subs({param: 0 for param in params})
    residual = sp.simplify(matrix * solution - rhs)
    if any(entry != 0 for entry in residual):
        return {"status": "not_in_span", "rank": int(matrix.rank())}
    return {
        "status": "ok",
        "coefficients": [_coeff_to_json(c) for c in list(solution)],
        "rank": int(matrix.rank()),
    }


def _adj_tree(a: tuple[Any, ...], c: tuple[Any, ...], n: int = 1) -> tuple[Any, ...]:
    tree = a
    for _ in range(n):
        tree = (tree, c)
    return tree


def _x_alphabet(depth: int, a_letter: int = 1, c_letter: int = 2) -> list[tuple[Any, ...]]:
    a = (int(a_letter),)
    c = (int(c_letter),)
    return [a] + [_adj_tree(a, c, i) for i in range(1, int(depth) - 1)]


def _area_leafs_embedding(tree: tuple[Any, ...], x_alphabet: set[tuple[Any, ...]]) -> fla.Elt:
    foliage_len = len(tuple(fla.foliage_iter(tree)))
    if foliage_len == 1 or tree in x_alphabet:
        return ops.areaFromTree(tree)
    return fla.leftHalfShuffleProduct(
        _area_leafs_embedding(tree[0], x_alphabet),
        _area_leafs_embedding(tree[1], x_alphabet),
    )


def _x_hall_set(depth: int, order: str = "standard", width: int = 2) -> list[tuple[Any, ...]]:
    if int(width) != 2:
        raise ValueError("X Hall data currently follows the two-letter notebook construction")
    basis = _basis(2, int(depth), order)
    hall_set = [tree for level in basis.data for tree in level]
    return [hall_set[0]] + hall_set[2:]


def _tree_element(tree: tuple[Any, ...], kind: str) -> fla.Elt:
    if kind == "hall_areas":
        return ops.areaFromTree(tree)
    if kind == "hall_integrals":
        return ops.lhsFromTree(tree)
    if kind == "dual_pbw":
        raise ValueError("dual_pbw requires the ambient Hall basis")
    raise ValueError(f"unknown generator kind: {kind}")


def _generator_levels(basis: fla.HallBasis, kind: str) -> list[list[tuple[tuple[Any, ...], fla.Elt]]]:
    levels: list[list[tuple[tuple[Any, ...], fla.Elt]]] = []
    with fla.UseRationalContext():
        for level in basis.data:
            entries = []
            for tree in level:
                if kind == "dual_pbw":
                    element = fla.S(fla.foliageFromTree(tree), basis)
                else:
                    element = _tree_element(tree, kind)
                entries.append((tree, element))
            levels.append(entries)
    return levels


def _shuffle_pairs(items: tuple[tuple[tuple[Any, ...], fla.Elt], ...]) -> tuple[list[tuple[Any, ...]], fla.Elt]:
    labels = [item[0] for item in items]
    if not items:
        return labels, fla.unitElt
    return labels, fla.shuffleProductMany(item[1] for item in items)


def _monomial_payload(labels: list[tuple[Any, ...]], element: fla.Elt | None = None) -> dict[str, Any]:
    payload: dict[str, Any] = {"factors": [_tree_payload(label) for label in labels]}
    if element is not None:
        payload["element"] = _elt_to_json(element)
    return payload


def _shuffle_polynomial_basis(
    d: int,
    m: int,
    order: str,
    kind: str,
    level: int | None = None,
    include_elements: bool = False,
) -> list[dict[str, Any]]:
    basis = _basis(d, m, order)
    variables = _generator_levels(basis, kind)
    levels = [int(level)] if level is not None else list(range(1, int(m) + 1))
    monomials: list[tuple[list[tuple[Any, ...]], fla.Elt]] = []
    with fla.UseRationalContext():
        for lev in levels:
            for combination in fla.expandSetsThroughGrading(variables, lev):
                monomials.append(_shuffle_pairs(combination))
    monomials.sort(key=lambda item: json.dumps([_tree_to_json(label) for label in item[0]], sort_keys=True))
    return [_monomial_payload(labels, element if include_elements else None) for labels, element in monomials]


def _monomial_entries(
    d: int,
    m: int,
    order: str,
    kind: str,
    level: int,
) -> list[tuple[list[tuple[Any, ...]], fla.Elt]]:
    basis = _basis(d, m, order)
    variables = _generator_levels(basis, kind)
    entries: list[tuple[list[tuple[Any, ...]], fla.Elt]] = []
    with fla.UseRationalContext():
        for combination in fla.expandSetsThroughGrading(variables, level):
            entries.append(_shuffle_pairs(combination))
    entries.sort(key=lambda item: json.dumps([_tree_to_json(label) for label in item[0]], sort_keys=True))
    return entries


def op_hall_set(args: dict[str, Any]) -> dict[str, Any]:
    basis = _basis(args["d"], args["m"], args.get("order", "lyndon"))
    return {
        "d": basis.d,
        "m": basis.m,
        "levels": [[_tree_payload(tree) for tree in level] for level in basis.data],
    }


def op_hall_areas(args: dict[str, Any]) -> dict[str, Any]:
    basis = _basis(args["d"], args["m"], args.get("order", "lyndon"))
    level = args.get("level")
    levels = [int(level)] if level is not None else list(range(1, basis.m + 1))
    out = []
    with fla.UseRationalContext():
        for lev in levels:
            for tree in basis.data[lev - 1]:
                out.append({**_tree_payload(tree), "element": _elt_to_json(ops.areaFromTree(tree))})
    return {"items": out}


def op_hall_integrals(args: dict[str, Any]) -> dict[str, Any]:
    basis = _basis(args["d"], args["m"], args.get("order", "lyndon"))
    level = args.get("level")
    levels = [int(level)] if level is not None else list(range(1, basis.m + 1))
    out = []
    with fla.UseRationalContext():
        for lev in levels:
            for tree in basis.data[lev - 1]:
                out.append({**_tree_payload(tree), "element": _elt_to_json(ops.lhsFromTree(tree))})
    return {"items": out}


def op_evaluate(args: dict[str, Any]) -> dict[str, Any]:
    with fla.UseRationalContext():
        return {"element": _elt_to_json(_expr_to_elt(args["expr"]))}


def op_in_terms_of(args: dict[str, Any]) -> dict[str, Any]:
    with fla.UseRationalContext():
        target = _expr_to_elt(args["target"])
        generators = [_expr_to_elt(expr) for expr in args["generators"]]
        return _exact_solve(target, generators)


def op_factor_hall(args: dict[str, Any]) -> dict[str, Any]:
    word = str(args["word"])
    basis = _basis(args.get("d", max(int(c) for c in word)), len(word), args.get("order", "lyndon"))
    factors = basis.factorIntoHallWords(word)
    return {"factors": [_tree_payload(factor) for factor in factors]}


def op_gram_rank(args: dict[str, Any]) -> dict[str, Any]:
    with fla.UseRationalContext():
        exprs = [_expr_to_elt(expr) for expr in args["exprs"]]
        words = _words_for(exprs)
        matrix = sp.Matrix([_coeff_vector(expr, words) for expr in exprs])
        gram = matrix * matrix.T
        return {
            "rank": int(matrix.rank()),
            "gram_rank": int(gram.rank()),
            "count": len(exprs),
            "gram": [[_coeff_to_json(value) for value in row] for row in gram.tolist()],
        }


def op_nullspace(args: dict[str, Any]) -> dict[str, Any]:
    with fla.UseRationalContext():
        exprs = [_expr_to_elt(expr) for expr in args["exprs"]]
        words = _words_for(exprs)
        matrix = sp.Matrix([_coeff_vector(expr, words) for expr in exprs]).T
        vectors = matrix.nullspace()
        return {
            "rank": int(matrix.rank()),
            "count": len(exprs),
            "nullity": len(vectors),
            "vectors": [[_coeff_to_json(value) for value in vector] for vector in vectors],
        }


def op_x_hall_data(args: dict[str, Any]) -> dict[str, Any]:
    depth = int(args["depth"])
    order = args.get("order", "standard")
    x_alphabet = _x_alphabet(depth, args.get("a", 1), args.get("c", 2))
    hall_set_x = _x_hall_set(depth, order, args.get("width", 2))
    return {
        "x_alphabet": [_tree_payload(tree) for tree in x_alphabet],
        "hall_set_x": [_tree_payload(tree) for tree in hall_set_x],
        "count": len(hall_set_x),
    }


def op_x_pairwise_rank(args: dict[str, Any]) -> dict[str, Any]:
    depth = int(args["depth"])
    order = args.get("order", "standard")
    include_matrix = bool(args.get("include_matrix", False))
    hall_set_x = _x_hall_set(depth, order, args.get("width", 2))
    x_alphabet = set(_x_alphabet(depth, args.get("a", 1), args.get("c", 2)))
    with fla.UseRationalContext():
        integrals = [ops.lhsFromTree(tree) for tree in hall_set_x]
        area_integrals = [_area_leafs_embedding(tree, x_alphabet) for tree in hall_set_x]

    def payload(items: list[fla.Elt]) -> dict[str, Any]:
        matrix = sp.Matrix([[_sympify_coeff(fla.dotprod(left, right)) for right in items] for left in items])
        out: dict[str, Any] = {
            "rank": int(matrix.rank()),
            "count": len(items),
            "full_rank": matrix.rank() == len(items),
            "nullity": len(items) - int(matrix.rank()),
        }
        nullspace = matrix.nullspace()
        if nullspace:
            out["nullspace"] = [[_coeff_to_json(value) for value in vector] for vector in nullspace]
        if include_matrix:
            out["matrix"] = [[_coeff_to_json(value) for value in row] for row in matrix.tolist()]
        return out

    return {
        "hall_set_x": [_tree_payload(tree) for tree in hall_set_x],
        "hall_integrals_x": payload(integrals),
        "hall_area_integrals_x": payload(area_integrals),
    }


def op_shuffle_polynomial_basis(args: dict[str, Any]) -> dict[str, Any]:
    items = _shuffle_polynomial_basis(
        int(args["d"]),
        int(args["m"]),
        args.get("order", "lyndon"),
        args.get("generators", "hall_areas"),
        args.get("level"),
        bool(args.get("include_elements", False)),
    )
    return {"items": items, "count": len(items)}


def op_factor_polynomial(args: dict[str, Any]) -> dict[str, Any]:
    with fla.UseRationalContext():
        target = _expr_to_elt(args["target"])
        level = args.get("level")
        if level is None:
            level = max((i for i, part in enumerate(target.data) if part), default=0)
        entries = _monomial_entries(
            int(args["d"]),
            int(args.get("m", level)),
            args.get("order", "lyndon"),
            args.get("generators", "hall_areas"),
            int(level),
        )
        solution = _exact_solve(target, [entry[1] for entry in entries])
        if solution["status"] != "ok":
            solution["basis_count"] = len(entries)
            return solution
        terms = []
        for coeff, (labels, element) in zip(solution["coefficients"], entries):
            if sp.sympify(coeff) != 0:
                terms.append({"coeff": coeff, "monomial": _monomial_payload(labels)})
        return {
            "status": "ok",
            "terms": terms,
            "basis_count": len(entries),
            "rank": solution["rank"],
        }


OPS = {
    "hall_set": op_hall_set,
    "hall_areas": op_hall_areas,
    "hall_integrals": op_hall_integrals,
    "evaluate": op_evaluate,
    "in_terms_of": op_in_terms_of,
    "factor_hall": op_factor_hall,
    "gram_rank": op_gram_rank,
    "nullspace": op_nullspace,
    "x_hall_data": op_x_hall_data,
    "x_pairwise_rank": op_x_pairwise_rank,
    "shuffle_polynomial_basis": op_shuffle_polynomial_basis,
    "factor_polynomial": op_factor_polynomial,
}


def dispatch(op: str, args: dict[str, Any] | None = None) -> dict[str, Any]:
    if op not in OPS:
        raise ValueError(f"unknown op: {op}")
    return OPS[op](args or {})


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Logos JSON driver for hallareas")
    parser.add_argument("op", choices=sorted(OPS))
    parser.add_argument("--json", default="{}", help="JSON object containing operation arguments")
    ns = parser.parse_args(argv)
    try:
        args = json.loads(ns.json)
        if not isinstance(args, dict):
            raise ValueError("--json must decode to an object")
        print(json.dumps(dispatch(ns.op, args), sort_keys=True))
        return 0
    except Exception as exc:  # pragma: no cover - CLI error formatting
        print(json.dumps({"error": type(exc).__name__, "message": str(exc)}, sort_keys=True), file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
