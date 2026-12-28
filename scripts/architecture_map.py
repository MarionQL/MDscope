#!/usr/bin/env python3
"""Reproducible, approximate static import/call maps for an MDscope checkout.

``--output DIR`` writes the JSON inventory (including declaration locations,
signatures and existing docstrings), DOT graphs and ``architecture.html``, a
self-contained searchable page of every function's callers and calls; ``--write-docs``
regenerates the package-dependency diagram in docs/developer/architecture.md
and ``--check-docs`` fails if it is stale (a test runs the check).

No MDscope import, trajectory I/O, or third-party graph packages are required.
Import edges include conditional and function-local imports. Call edges include
only statically resolvable local/imported function names and self/cls methods.
"""
from __future__ import annotations

import argparse
import ast
import json
import os
import shlex
import re
from urllib.parse import unquote, urlsplit
import platform
import subprocess
from importlib import metadata
from pathlib import Path


def module_name(path: Path, root: Path) -> str:
    parts = path.relative_to(root).with_suffix("").parts
    if parts[-1] == "__init__":
        parts = parts[:-1]
    return ".".join((root.name, *parts))


def import_base(source: str, node: ast.ImportFrom, is_package: bool) -> str:
    if node.level == 0:
        return node.module or ""
    namespace = source.split(".")
    if not is_package:
        namespace.pop()
    for _ in range(node.level - 1):
        if namespace:
            namespace.pop()
    return ".".join((*namespace, *(node.module.split(".") if node.module else ())))



FUNCTION_NODES = (ast.FunctionDef, ast.AsyncFunctionDef)


def declarations(tree: ast.Module):
    """Module-level functions and classes, each class followed by its immediate methods, in source order."""
    for node in tree.body:
        if isinstance(node, FUNCTION_NODES):
            yield node.name, "function", node
        elif isinstance(node, ast.ClassDef):
            yield node.name, "class", node
            yield from ((f"{node.name}.{method.name}", "method", method) for method in node.body
                        if isinstance(method, FUNCTION_NODES))


def import_phase(node: ast.AST, parents: dict) -> str:
    """``deferred`` for an import inside a function or lambda, else ``module_load``."""
    while node in parents:
        node = parents[node]
        if isinstance(node, (*FUNCTION_NODES, ast.Lambda)):
            return "deferred"
    return "module_load"


def module_imports(name: str, tree: ast.Module, modules: dict):
    """Each import of a module, in walk order: the name it binds (``None`` for a ``from`` base), the
    target that name stands for, the module it imports and its node."""
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            for item in node.names:
                top = item.name.split(".")[0]
                yield item.asname or top, item.name if item.asname else top, item.name, node
        elif isinstance(node, ast.ImportFrom):
            base = import_base(name, node, modules[name].name == "__init__.py")
            yield None, None, base, node
            for item in (item for item in node.names if item.name != "*"):
                target = ".".join(filter(None, (base, item.name)))
                yield item.asname or item.name, target, target, node


def source_index(modules: dict, trees: dict, root: Path) -> dict:
    """Index declarations and existing documentation without importing code."""
    def entry(node, *, signature=None):
        result = {
            "line": node.lineno,
            "end_line": node.end_lineno,
            "docstring": ast.get_docstring(node),
        }
        if signature is not None:
            result["signature"] = signature
        return result

    def function(node):
        prefix = "async def " if isinstance(node, ast.AsyncFunctionDef) else "def "
        signature = prefix + node.name + "(" + ast.unparse(node.args) + ")"
        if node.returns is not None:
            signature += " -> " + ast.unparse(node.returns)
        return entry(node, signature=signature)

    index = {}
    for name, tree in sorted(trees.items()):
        symbols = {qualified: {"kind": kind, **(entry(node) if kind == "class" else function(node))}
                   for qualified, kind, node in declarations(tree)}
        index[name] = {
            "path": modules[name].relative_to(root).as_posix(),
            "docstring": ast.get_docstring(tree),
            "symbols": symbols,
        }
    return index


def documentation_review(index: dict) -> dict:
    """Count indexed documentation and list review candidates, not quality scores.

    Priority is a coarse package-role heuristic, never a requirement to add
    docstrings or a claim that private symbols lack scientific significance.
    """
    groups = {}
    candidates = []
    for module, entry in sorted(index.items()):
        path = entry["path"]
        role = path.split("/")[0] if "/" in path else "package_root"
        priority = ("scientific_or_recovery" if role in {
            "core", "observables", "interactions", "mechanisms", "statistics",
            "pipeline", "systems"} else "interface_or_support")
        counts = groups.setdefault(role, {
            "modules": 0, "documented_modules": 0,
            "declarations": 0, "documented_declarations": 0,
        })
        counts["modules"] += 1
        counts["documented_modules"] += int(bool(entry["docstring"]))
        if not entry["docstring"]:
            candidates.append({"module": module, "symbol": None, "path": path,
                               "line": 1, "priority": priority})
        for name, symbol in sorted(entry["symbols"].items()):
            counts["declarations"] += 1
            counts["documented_declarations"] += int(bool(symbol["docstring"]))
            if not symbol["docstring"] and all(
                    not part.startswith("_") for part in name.split(".")):
                candidates.append({"module": module, "symbol": name, "path": path,
                                   "line": symbol["line"], "priority": priority})
    candidates.sort(key=lambda row: (
        row["priority"] != "scientific_or_recovery", row["path"], row["line"],
        row["symbol"] or ""))
    return {"by_package": groups, "candidates": candidates,
            "limitations": "Counts include direct indexed declarations only; "
                           "candidates omit private names and are not quality scores."}


def inspect_package(root: Path) -> dict:
    """Return only provable static relationships; never import any target code."""
    root = Path(root).resolve()
    paths = sorted(root.rglob("*.py"))
    modules = {module_name(p, root): p for p in paths}
    trees = {name: ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
             for name, path in modules.items()}
    imports: dict[str, dict[str, str]] = {}
    module_edges: set[tuple[str, str]] = set()
    import_sites: set[tuple[str, str, int, str]] = set()
    functions: dict[str, ast.AST] = {}
    for name, tree in trees.items():
        aliases: dict[str, str] = {}
        parents = {child: parent for parent in ast.walk(tree)
                   for child in ast.iter_child_nodes(parent)}

        for alias, value, target, node in module_imports(name, tree, modules):
            if alias is not None:
                aliases[alias] = value
            if target in modules and target != name:
                module_edges.add((name, target))
                import_sites.add((name, target, node.lineno, import_phase(node, parents)))
        imports[name] = aliases
        functions.update((f"{name}.{qualified}", node) for qualified, kind, node in declarations(tree)
                         if kind != "class")

    calls: set[tuple[str, str]] = set()
    for func_name, func_node in functions.items():
        # An __init__.py package name prefixes child modules: choose the
        # most specific module, not its parent package.
        module = max((m for m in modules if func_name.startswith(m + ".")),
                     key=len)
        local_class = func_name.removeprefix(module + ".").rsplit(".", 1)[0]
        if local_class == func_name.removeprefix(module + "."):
            local_class = None
        aliases = imports[module]
        for node in ast.walk(func_node):
            if not isinstance(node, ast.Call):
                continue
            parts = []
            current = node.func
            while isinstance(current, ast.Attribute):
                parts.append(current.attr)
                current = current.value
            if isinstance(current, ast.Name):
                parts.append(current.id)
            else:
                continue
            parts.reverse()
            if not parts:
                continue
            if parts[0] in ("self", "cls") and local_class and len(parts) == 2:
                candidate = f"{module}.{local_class}.{parts[1]}"
            elif parts[0] in aliases:
                candidate = ".".join((aliases[parts[0]], *parts[1:]))
            else:
                candidate = ".".join((module, *parts))
            if candidate in functions:
                calls.add((func_name, candidate))

    return {
        "modules": sorted(modules),
        "source_index": source_index(modules, trees, root),
        "imports": sorted([list(edge) for edge in module_edges]),
        "import_sites": [
            {"source": source, "target": target, "line": line, "phase": phase}
            for source, target, line, phase in sorted(import_sites)
        ],
        "functions": sorted(functions),
        "calls": sorted([list(edge) for edge in calls]),
        "cycles": cycles(set(modules), module_edges),
        "limitations": [
            "Static source graph, not measured runtime execution.",
            "Conditional and function-local imports are included as potential dependencies.",
            "Import-site phase is module_load or deferred; module_load may still be conditional.",
            "Call edges are approximate: dynamic dispatch, decorators, reexports, shadowed names, "
            "higher-order functions and imported C extensions are not resolved.",
            "Only module-level functions and immediate class methods are call nodes.",
            "Source index includes direct declarations only; conditional definitions, "
            "nested declarations and runtime-generated symbols are not enumerated. "
            "Docstrings are copied verbatim after indentation cleanup, not validated.",
        ],
    }


def cycles(nodes: set[str], edges: set[tuple[str, str]]) -> list[list[str]]:
    """Return strongly connected components with more than one module."""
    adjacency = {node: [] for node in nodes}
    for source, target in edges:
        adjacency[source].append(target)
    index = 0
    stack = []
    active = set()
    positions = {}
    low = {}
    components = []

    def visit(node):
        nonlocal index
        positions[node] = low[node] = index
        index += 1
        stack.append(node)
        active.add(node)
        for other in sorted(adjacency[node]):
            if other not in positions:
                visit(other)
                low[node] = min(low[node], low[other])
            elif other in active:
                low[node] = min(low[node], positions[other])
        if low[node] == positions[node]:
            start = stack.index(node)
            part = stack[start:]
            del stack[start:]
            active.difference_update(part)
            if len(part) > 1:
                components.append(sorted(part))

    for node in sorted(nodes):
        if node not in positions:
            visit(node)
    return sorted(components)


def write_dot(path: Path, name: str, nodes: list[str], edges: list[list[str]]):
    with path.open("w", encoding="utf-8") as handle:
        handle.write(f"digraph {name} {{" + "\n  rankdir=LR;\n  overlap=false;\n")
        for node in nodes:
            handle.write("  " + json.dumps(node) + ";\n")
        for source, target in edges:
            handle.write("  " + json.dumps(source) + " -> " +
                         json.dumps(target) + ";\n")
        handle.write("}\n")


def write_page(path: Path, graph: dict, revision: str | None) -> None:
    """Write the searchable source map: one offline HTML file with the graph embedded as JSON."""
    fields = ("modules", "functions", "source_index", "imports", "calls", "limitations")
    data = json.dumps({**{name: graph[name] for name in fields}, "revision": revision, "repository": REPOSITORY},
                      sort_keys=True, separators=(",", ":"))
    # An escaped "<" keeps any docstring from closing the script element that holds the data.
    path.write_text(PAGE_TEMPLATE.read_text(encoding="utf-8").replace("__GRAPH__", data.replace("<", "\\u003c")),
                    encoding="utf-8")


def git_revision(repo_root: Path) -> str | None:
    try:
        result = subprocess.run(
            ["git", "-C", str(repo_root), "rev-parse", "HEAD"],
            capture_output=True, text=True, check=False,
        )
    except OSError:
        return None
    return result.stdout.strip() if result.returncode == 0 else None


REPO = Path(__file__).resolve().parents[1]
ARCHITECTURE_DOC = REPO / "docs/developer/architecture.md"
PAGE_TEMPLATE = REPO / "scripts/architecture_page.html"
REPOSITORY = "https://github.com/MarionQL/MDscope"
LAYERING_TEST = REPO / "tests/contracts/test_import_layering.py"
BEGIN = ("<!-- BEGIN GENERATED package dependencies; "
         "regenerate with: python scripts/architecture_map.py --write-docs -->")
END = "<!-- END GENERATED package dependencies -->"


def layering_exceptions(test_path: Path = LAYERING_TEST) -> set[tuple[str, str]]:
    """Module imports the layering test allows, as (importer, imported) names."""
    tree = ast.parse(test_path.read_text(encoding="utf-8"))
    allowed = next(ast.literal_eval(node.value) for node in tree.body
                   if isinstance(node, ast.Assign)
                   and any(getattr(t, "id", None) == "ALLOWED" for t in node.targets))
    return {("mdscope." + path.removesuffix(".py").replace("/", "."), "mdscope." + module)
            for path, module in allowed}


def _unit(module: str) -> str:
    """The top-level subpackage or module that contains *module*."""
    parts = module.split(".")
    return parts[1] if len(parts) > 1 else parts[0]


def package_dependency_mermaid(graph: dict, exceptions: set[tuple[str, str]]) -> str:
    """Deterministic Mermaid graph of top-level units, transitively reduced.

    Units that import each other are merged, an edge implied by a longer path
    is dropped, and allowed layering exceptions are listed instead of drawn
    so they do not distort the layer order.
    """
    modules = set(graph["modules"])
    packages = {_unit(m) for m in modules if m.count(".") > 1}
    units = {_unit(m) for m in modules} - {"mdscope"}
    # An excepted import statement also records its parent packages: skip the line.
    excepted = {(s["source"], s["line"]) for s in graph["import_sites"]
                if (s["source"], s["target"]) in exceptions}
    phases: dict[tuple[str, str], set[str]] = {}
    for site in graph["import_sites"]:
        source, target = _unit(site["source"]), _unit(site["target"])
        if source != target and "mdscope" not in (source, target) and \
                (site["source"], site["line"]) not in excepted:
            phases.setdefault((source, target), set()).add(site["phase"])
    merged = {m: tuple(group) for group in cycles(units, set(phases)) for m in group}
    node = {u: merged.get(u, (u,)) for u in units}
    edges: dict[tuple[tuple, tuple], set[str]] = {}
    for (source, target), phase in phases.items():
        if node[source] != node[target]:
            edges.setdefault((node[source], node[target]), set()).update(phase)
    adjacency: dict[tuple, set[tuple]] = {}
    for source, target in edges:
        adjacency.setdefault(source, set()).add(target)

    def implied(source, target):
        stack, seen = [n for n in adjacency[source] if n != target], set()
        while stack:
            current = stack.pop()
            if current == target:
                return True
            if current not in seen:
                seen.add(current)
                stack.extend(adjacency.get(current, ()))
        return False

    def ident(group):
        return "_".join(group)

    def label(group):
        return " + ".join(f"{u}/" if u in packages else f"{u}.py" for u in group)

    lines = ["```mermaid", "flowchart TD"]
    lines += [f'    {ident(g)}["{label(g)}"]' for g in sorted(set(node.values()))]
    for (source, target), phase in sorted(edges.items()):
        if not implied(source, target):
            arrow = "-->" if "module_load" in phase else "-.->"
            lines.append(f"    {ident(source)} {arrow} {ident(target)}")
    lines.append("```")
    notes = [f"- `{label(g)}` import each other and are drawn as one node."
             for g in sorted(set(merged.values()))]
    notes += [f"- Allowed layering exception, not drawn: `{a.removeprefix('mdscope.')}` → "
              f"`{b.removeprefix('mdscope.')}`." for a, b in sorted(exceptions)]
    return "\n".join(lines + [""] + notes)


def update_docs(graph: dict, path: Path = ARCHITECTURE_DOC, *, check: bool = False) -> bool:
    """Rewrite the generated block in *path*; return whether it was out of date."""
    raw = path.read_bytes().decode("utf-8")
    newline = "\r\n" if "\r\n" in raw else "\n"
    text = raw.replace("\r\n", "\n")
    start, end = text.index(BEGIN), text.index(END) + len(END)
    block = "\n".join((BEGIN, package_dependency_mermaid(graph, layering_exceptions()), END))
    updated = text[:start] + block + text[end:]
    if updated != text and not check:
        path.write_bytes(updated.replace("\n", newline).encode("utf-8"))
    return updated != text



def toggle_fence(token: str, fence: str | None) -> str | None:
    """The open code fence after a fence marker: it opens one, or closes a matching open one."""
    if fence is None:
        return token
    return None if token[0] == fence[0] and len(token) >= len(fence) else fence


def heading_section(line: str, number: int, used: set) -> dict | None:
    """An ATX heading's section, with a unique anchor (recorded in ``used``)."""
    heading = re.match(r"^(#{1,6})\s+(.+?)\s*$", line)
    if not heading:
        return None
    level, title = len(heading[1]), heading[2]
    title = re.sub(r"\s+#+$", "", title)
    base = re.sub(r"[^\w -]", "", title.lower()).replace(" ", "-")
    anchor, suffix = base, 1
    while anchor in used:
        anchor = f"{base}-{suffix}"
        suffix += 1
    used.add(anchor)
    return {"title": title, "anchor": anchor, "level": level, "start_line": number}


def local_links(line: str, number: int, path: Path, repo: Path):
    """The inline links of one Markdown line that stay in the repository."""
    for match in re.finditer(r"\[[^\]\n]*\]\(([^)\s]+)\)", line):
        url = match[1]
        parsed = urlsplit(url)
        if parsed.scheme or parsed.netloc:
            continue
        target = (path.parent / unquote(parsed.path)).resolve() if parsed.path else path
        try:
            relative = target.relative_to(repo).as_posix()
        except ValueError:
            relative = None
        yield {"line": number, "url": url, "target": relative, "anchor": unquote(parsed.fragment),
               "exists": relative is not None and target.exists()}


def documentation_index(repo: Path) -> dict:
    """Index ATX headings and inline local Markdown links outside fenced code.

    External URLs, reference-style links and HTML anchors are not validated.
    Section ranges include descendants; character counts include headings.
    """
    repo = repo.resolve()
    paths = sorted({*repo.glob("*.md"), *(repo / "docs").rglob("*.md"),
                    *(repo / "scripts").rglob("*.md"), *(repo / ".github").rglob("*.md")})
    documents = {}
    for path in paths:
        name = path.relative_to(repo).as_posix()
        lines = path.read_text(encoding="utf-8").splitlines(keepends=True)
        sections, links, used = [], [], set()
        fence = None
        for number, line in enumerate(lines, 1):
            marker = re.match(r"^\s{0,3}(\x60{3,}|~{3,})", line)
            if marker:
                fence = toggle_fence(marker[1], fence)
                continue
            if fence is not None:
                continue
            section = heading_section(line, number, used)
            if section:
                sections.append(section)
            links.extend(local_links(line, number, path, repo))
        for i, section in enumerate(sections):
            stop = next((other["start_line"] - 1 for other in sections[i+1:]
                         if other["level"] <= section["level"]), len(lines))
            section["end_line"] = stop
            section["characters"] = sum(map(len, lines[section["start_line"]-1:stop]))
        documents[name] = {"sections": sections, "links": links,
                           "characters": sum(map(len, lines)), "incoming": []}
    broken = []
    for name, document in documents.items():
        for link in document["links"]:
            target = documents.get(link["target"])
            if not link["exists"] or (target is not None and link["anchor"] and
                    not any(s["anchor"] == link["anchor"] for s in target["sections"])):
                broken.append({"source": name, **link})
            if target is not None and link["target"] != name:
                target["incoming"].append({"source": name, "line": link["line"],
                                           "anchor": link["anchor"]})
    return {"documents": documents, "broken_links": broken}


def read_documentation_section(repo: Path, reference: str, index: dict) -> str:
    """Retrieve an indexed heading and its subtree, or list headings for a file."""
    path, _, anchor = reference.partition("#")
    document = index["documents"].get(path)
    if document is None:
        raise ValueError(f"Unknown documentation file: {path}")
    if not anchor:
        return "\n".join(
            f"{path}#{s['anchor']}  (lines {s['start_line']}-{s['end_line']})"
            for s in document["sections"]) + "\n"
    section = next((s for s in document["sections"] if s["anchor"] == anchor), None)
    if section is None:
        raise ValueError(f"Unknown documentation section: {reference}")
    lines = (repo / path).read_text(encoding="utf-8").splitlines(keepends=True)
    return "".join(lines[section["start_line"]-1:section["end_line"]])


def changed_files(repo: Path, baseline: str) -> list[str]:
    """Include both sides of renames, committed, staged, unstaged and untracked paths."""
    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo), *args])

    # --no-renames exposes both old and new paths and avoids similarity thresholds.
    common = ("--name-only", "--no-renames", "-z")
    chunks = [git("diff", *common, baseline, "HEAD", "--"),
              git("diff", *common, "--cached", "--"),
              git("diff", *common, "--"),
              git("ls-files", "--others", "--exclude-standard", "-z")]
    return sorted({os.fsdecode(part) for chunk in chunks for part in chunk.split(b"\0") if part})


def referenced_modules(module: str, node: ast.AST, is_package: bool):
    """The module names one test node refers to: its imports, and dotted ``mdscope.``/``tests.`` strings."""
    if isinstance(node, ast.Import):
        yield from (item.name for item in node.names)
    elif isinstance(node, ast.ImportFrom):
        base = import_base(module, node, is_package)
        yield base
        yield from (".".join(filter(None, (base, item.name))) for item in node.names)
    elif (isinstance(node, ast.Constant) and isinstance(node.value, str)
          and node.value.startswith(("mdscope.", "tests."))):
        yield node.value


def record_test_function(node: ast.AST, functions: list, fixtures: list) -> None:
    """Record a fixture's name, or a test's declaration."""
    decorators = [ast.unparse(d) for d in node.decorator_list]
    if any(d.startswith(("pytest.fixture", "fixture")) for d in decorators):
        fixtures.append(node.name)
    if node.name.startswith("test_"):
        functions.append({"name": node.name, "line": node.lineno,
                          "arguments": [arg.arg for arg in node.args.args],
                          "decorators": decorators})


def test_inventory(repo: Path, graph: dict) -> dict:
    """Index test/support imports, fixture requests, markers and source locations.

    This is an AST inventory, not pytest collection: parametrization, plugins,
    autouse fixtures and dynamically constructed node IDs require pytest itself.
    """
    tests = repo / "tests"
    files = {module_name(path, tests): path for path in sorted(tests.rglob("*.py"))
             if "__pycache__" not in path.parts}
    modules = set(graph["modules"]) | set(files)
    aliases = {name.removeprefix("tests."): name for name in files
               if name.count(".") == 1}
    inventory = {}
    for module, path in files.items():
        source = path.read_text(encoding="utf-8")
        tree = ast.parse(source, filename=str(path))
        deps, literals, functions, fixtures = set(), set(), [], []

        def record(name):
            name = aliases.get(name, name)
            if name in modules and name != module:
                deps.add(name)

        for node in ast.walk(tree):
            for name in referenced_modules(module, node, path.name == "__init__.py"):
                record(name)
            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                literals.add(node.value)
            elif isinstance(node, FUNCTION_NODES):
                record_test_function(node, functions, fixtures)
        rel = path.relative_to(repo).as_posix()
        inventory[rel] = {"module": module, "dependencies": sorted(deps),
                          "literals": sorted(literals), "fixtures": sorted(fixtures),
                          "declarations": sorted(functions, key=lambda row: row["line"]),
                          "lines": len(source.splitlines()),
                          "collected_module_candidate": path.name.startswith("test_")}
    return inventory


def affected_tests(repo: Path, paths: list[str], graph: dict | None = None) -> dict:
    """Select advisory module-level checks using reverse imports and safety rules.

    Path-only changes cannot prove unchanged estimands, dynamic dispatch or saved
    schemas. Explicit boundary rules are deliberately broader than static edges.
    """
    repo = repo.resolve()
    graph = graph if graph is not None else inspect_package(repo / "src/mdscope")
    inventory = test_inventory(repo, graph)
    candidates = {p: row for p, row in inventory.items() if row["collected_module_candidate"]}
    reasons: dict[str, set[str]] = {}
    checks: set[str] = set()
    fallback: set[str] = set()
    reverse: dict[str, set[str]] = {}
    for consumer, dependency in [*graph["imports"], *((row["module"], dep)
            for row in inventory.values() for dep in row["dependencies"])]:
        reverse.setdefault(dependency, set()).add(consumer)
    production = {"src/mdscope/" + row["path"]: name
                  for name, row in graph["source_index"].items()}

    def add(path, reason):
        reasons.setdefault(path, set()).add(reason)

    def group(names, reason):
        for p in candidates:
            if p.split("/")[1] in names:
                add(p, reason)

    def full(reason):
        fallback.add(reason)
        for p in candidates:
            add(p, reason)

    def consumers(name, reason):
        seen, pending = set(), [name]
        while pending:
            current = pending.pop()
            if current in seen:
                continue
            seen.add(current)
            pending.extend(reverse.get(current, ()))
        for p, row in candidates.items():
            if row["module"] in seen:
                add(p, reason)
        return seen

    normalized = sorted({Path(p).as_posix() for p in paths})
    for p in normalized:
        if p == "__unresolved_git_baseline__":
            full("Git baseline unavailable")
            checks.update(("configuration validation", "documentation links/diagram",
                           "figure review", "real-data validation"))
        elif p in candidates:
            consumers(inventory[p]["module"], f"changed test or test importer: {p}")
        elif p.startswith("tests/"):
            full(f"shared fixture, test asset or deleted test: {p}")
            if p.startswith(("tests/data/", "tests/real_data/")):
                checks.add("real-data validation")
        elif p in production:
            name = production[p]
            unit = _unit(name)
            seen = consumers(name, f"direct/transitive production import: {p}")
            if not any(row["module"] in seen for row in candidates.values()):
                full(f"no static test consumer resolved: {p}")
            group({"contracts"}, f"architecture/registry contracts: {p}")
            if unit in {"config", "config_schema", "contracts", "registry", "planning", "mdscope"} or p.endswith("/__init__.py"):
                full(f"shared configuration/registry/schema or package boundary: {p}")
                checks.add("configuration validation")
            elif unit in {"core", "observables", "interactions", "mechanisms", "systems"}:
                group({"integration", "pipeline", "statistics"},
                      f"scientific/recovery and saved-measurement consumers: {p}")
                checks.add("real-data validation")
            elif unit == "statistics":
                group({"reporting", "integration", "statistics"}, f"saved inference consumers: {p}")
                checks.add("real-data validation (when affected statistics path requires it)")
            elif unit == "pipeline":
                group({"pipeline", "integration", "statistics", "reporting", "interfaces"},
                      f"dynamic execution, recovery and publication boundaries: {p}")
                checks.update(("configuration validation", "real-data validation"))
            elif unit == "reporting":
                group({"reporting", "integration"}, f"dynamic rendering/publication consumers: {p}")
                checks.add("figure review")
            elif unit in {"cli", "authoring"}:
                group({"interfaces", "integration"}, f"CLI authoring entry points: {p}")
                checks.add("configuration validation")
            else:
                full(f"unclassified production boundary: {p}")
            checks.add("documentation links/diagram")
        elif p.endswith(".md"):
            checks.add("documentation links/diagram")
            group({"contracts"}, f"documentation contracts: {p}")
            for path in (path for path, row in candidates.items()
                         if any(p in value or Path(p).name == value for value in row["literals"])):
                add(path, f"documentation reference: {p}")
            if p in {"README.md", "docs/USAGE.md", "docs/VALIDATION.md"}:
                group({"integration"}, f"documented executable workflows: {p}")
        elif p.endswith((".yaml", ".yml", ".toml")):
            full(f"configuration, environment or CI boundary: {p}")
            checks.add("configuration validation")
            if p.startswith(".github/workflows/"):
                checks.update(("figure review", "real-data validation"))
        elif p.startswith("scripts/") and (repo / p).is_file():
            referencing = [path for path, row in candidates.items()
                           if any(Path(p).name in value for value in row["literals"])]
            for path in referencing:
                add(path, f"script reference: {p}")
            if "preview" in p or "gallery" in p:
                group({"reporting"}, f"dynamic figure review scripts: {p}")
                checks.add("figure review")
            elif p.endswith("check_config_contracts.py"):
                checks.add("configuration validation")
            elif p.endswith("architecture_map.py"):
                group({"contracts"}, f"architecture tooling: {p}")
                checks.add("documentation links/diagram")
            elif not referencing:
                full(f"script dependency not resolved: {p}")
                checks.add("real-data validation")
        else:
            full(f"unknown or deleted path: {p}")
            checks.update(("configuration validation", "documentation links/diagram",
                           "figure review", "real-data validation"))
    selected = sorted(reasons)
    argv = ["python", "-m", "pytest", "-q", *selected] if selected else []
    if selected and len(selected) == len(candidates):
        argv = ["python", "-m", "pytest", "-q", "tests"]
    return {"changed_files": normalized, "selected_modules": selected,
            "reasons": {p: sorted(reasons[p]) for p in selected},
            "selected_count": len(selected), "full_count": len(candidates),
            "fallback_reasons": sorted(fallback), "non_pytest_checks": sorted(checks),
            "pytest_argv": argv, "pytest_command": shlex.join(argv) if argv else None,
            "optional_benchmark_command": ("python -m pytest -q -s -m benchmark tests/benchmarks"
                                           if any(p.startswith("tests/benchmarks/") for p in selected) else None),
            "limitations": ["Advisory module selection; required merge checks are unchanged.",
                            "Static imports and conservative boundary rules cannot prove runtime coverage.",
                            "Default pytest markers apply; explicitly run optional benchmarks as required."]}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--package-root", type=Path, default=REPO / "src/mdscope")
    parser.add_argument("--output", type=Path,
                        help="Directory for the searchable page, DOT graphs and machine-readable inventory")
    docs = parser.add_mutually_exclusive_group()
    docs.add_argument("--write-docs", action="store_true",
                      help=f"Regenerate the package diagram in {ARCHITECTURE_DOC.name}")
    docs.add_argument("--check-docs", action="store_true",
                      help="Exit 1 if the package diagram in the docs is out of date")
    parser.add_argument("--docs-section", metavar="FILE[#ANCHOR]",
                        help="List headings or print one section; no source scan")
    parser.add_argument("--check-links", action="store_true",
                        help="Validate local inline Markdown links and heading anchors")
    parser.add_argument("--affected-tests", action="store_true",
                        help="Advisory module selection, reasons and executable pytest command (JSON)")
    parser.add_argument("--baseline", default="origin/main", help="Git comparison ref")
    parser.add_argument("--changed-file", action="append", default=None,
                        help="Explicit repository-relative path; repeat to bypass Git discovery")
    parser.add_argument("--test-inventory", action="store_true",
                        help="Print static test/support dependency and declaration inventory (JSON)")
    args = parser.parse_args()
    if args.affected_tests or args.test_inventory:
        graph = inspect_package(REPO / "src/mdscope")
        if args.test_inventory:
            payload = test_inventory(REPO, graph)
        else:
            try:
                paths = args.changed_file if args.changed_file is not None else changed_files(REPO, args.baseline)
            except (OSError, subprocess.CalledProcessError):
                paths = ["__unresolved_git_baseline__"]
            payload = affected_tests(REPO, paths, graph)
        print(json.dumps(payload, indent=2, sort_keys=True))
        return 0
    if args.docs_section or args.check_links:
        index = documentation_index(REPO)
        if args.docs_section:
            try:
                print(read_documentation_section(REPO, args.docs_section, index), end="")
            except ValueError as exc:
                parser.error(str(exc))
        if args.check_links:
            for link in index["broken_links"]:
                print(f"{link['source']}:{link['line']}: {link['url']}")
            if index["broken_links"]:
                return 1
            print("Local documentation links: current")
        if not (args.output or args.write_docs or args.check_docs):
            return 0
    root = args.package_root.resolve()
    if not (root / "__init__.py").is_file():
        parser.error(f"Not a Python package: {root}")
    if not (args.output or args.write_docs or args.check_docs):
        parser.error("Give --output, --write-docs or --check-docs")
    graph = inspect_package(root)
    if args.write_docs or args.check_docs:
        stale = update_docs(graph, check=args.check_docs)
        print(f"{ARCHITECTURE_DOC.name}: {'out of date' if stale else 'current'}"
              + (" (rewritten)" if stale and args.write_docs else ""))
        if stale and args.check_docs:
            return 1
        if args.output is None:
            return 0
    try:
        installed_version = metadata.version(root.name)
    except metadata.PackageNotFoundError:
        installed_version = None
    graph["environment"] = {
        "git_sha": git_revision(root.parents[1]),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "installed_distribution_version": installed_version,
        "source": root.as_posix(),
    }
    args.output.mkdir(parents=True, exist_ok=True)
    write_dot(args.output / "modules.dot", "module_imports",
              graph["modules"], graph["imports"])
    write_dot(args.output / "calls.dot", "statically_resolved_calls",
              graph["functions"], graph["calls"])
    write_page(args.output / "architecture.html", graph, graph["environment"]["git_sha"])
    (args.output / "architecture.json").write_text(
        json.dumps(graph, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    index = documentation_index(REPO)
    (args.output / "documentation_index.json").write_text(
        json.dumps(index, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    nodes = sorted(index["documents"])
    edges = sorted({(name, link["target"]) for name, doc in index["documents"].items()
                    for link in doc["links"] if link["target"] in index["documents"]
                    and link["target"] != name})
    write_dot(args.output / "documentation.dot", "documentation_references", nodes, edges)
    review = documentation_review(graph["source_index"])
    (args.output / "documentation_review.json").write_text(
        json.dumps(review, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(f"Documentation review candidates: {len(review['candidates'])}")
    print(f"Modules: {len(graph['modules'])}; import edges: {len(graph['imports'])}; "
          f"resolved call edges: {len(graph['calls'])}; "
          f"import SCCs: {len(graph['cycles'])}")
    print(f"Revision: {graph['environment']['git_sha'] or 'unknown'}")
    print(f"Graph files: {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
