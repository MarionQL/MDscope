"""Functions in the package and scripts nest at most three block levels.

A function's body is level 0. Each ``if``/``for``/``while``/``with``/``try``
body and each nested ``def`` or ``class`` body is one level deeper; a
``match`` case body is two (the ``match``, then the ``case``). ``elif``,
``else``, ``except`` and ``finally`` stay at their statement's level, and
comprehensions and lambdas are expressions, so they add none. Flatten deeper
code with a guard clause, a filtered iteration or a named helper.
"""
import ast
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
SOURCES = sorted((*(ROOT / "src" / "mdscope").rglob("*.py"), *(ROOT / "scripts").rglob("*.py")))
MAXIMUM = 3
FUNCTIONS = (ast.FunctionDef, ast.AsyncFunctionDef)
BLOCKS = (ast.For, ast.AsyncFor, ast.While, ast.With, ast.AsyncWith, ast.Try, ast.TryStar)


def _bodies(statement, level):
    """Each statement list nested in ``statement``, with the level its statements sit at."""
    if isinstance(statement, (*FUNCTIONS, ast.ClassDef)):
        return [(statement.body, level + 1)]
    if isinstance(statement, ast.If):
        orelse = statement.orelse
        # An elif starts at its if's column; an if inside an else block is indented.
        chained = len(orelse) == 1 and isinstance(orelse[0], ast.If) and orelse[0].col_offset == statement.col_offset
        return [(statement.body, level + 1), (orelse, level if chained else level + 1)]
    if isinstance(statement, ast.Match):
        return [(case.body, level + 2) for case in statement.cases]
    if isinstance(statement, BLOCKS):
        handlers = [handler.body for handler in getattr(statement, "handlers", ())]
        return [(body, level + 1) for body in (statement.body, getattr(statement, "orelse", []),
                                               getattr(statement, "finalbody", []), *handlers)]
    return []


def depth(statements, level=0):
    """The deepest level reached by ``statements``, which sit at ``level``."""
    return max((depth(body, inner) for statement in statements for body, inner in _bodies(statement, level)),
               default=level)


def _definitions(tree):
    """Module-level functions and the methods of module-level classes."""
    for node in tree.body:
        if isinstance(node, FUNCTIONS):
            yield node.name, node
        elif isinstance(node, ast.ClassDef):
            yield from ((f"{node.name}.{item.name}", item) for item in node.body if isinstance(item, FUNCTIONS))


@pytest.mark.parametrize(("source", "expected"), [
    ("pass", 0),
    ("if a:\n    pass\nelif b:\n    pass\nelse:\n    pass", 1),
    ("if a:\n    pass\nelse:\n    if b:\n        pass", 2),
    ("for a in b:\n    try:\n        pass\n    except E:\n        if c:\n            pass", 3),
    ("def inner():\n    while a:\n        pass", 2),
    ("match a:\n    case 1:\n        pass", 2),
    ("x = [y for y in z if y]\nf = lambda: 0", 0),
])
def test_depth_counts_indented_blocks(source, expected):
    assert depth(ast.parse(source).body) == expected


def test_functions_nest_at_most_three_block_levels():
    deep = [f"{path.relative_to(ROOT).as_posix()}:{node.lineno} {name} reaches level {level}"
            for path in SOURCES
            for name, node in _definitions(ast.parse(path.read_text(encoding="utf-8"), filename=str(path)))
            for level in (depth(node.body),) if level > MAXIMUM]
    assert not deep, "Flatten with guard clauses, filtered iteration or helpers:\n" + "\n".join(deep)
