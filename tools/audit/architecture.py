#!/usr/bin/env python3
"""Inventory static Python dependencies without importing ShakeLab.

Run from any directory. Output JSON to stdout; diagnostics to stderr.
Requires Python 3.10+. An import graph is not a runtime trace.
"""

from __future__ import annotations

import ast
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tokenize
from collections import Counter, defaultdict


ROOT = Path(__file__).resolve().parents[2]


def git(*args):
    """Return Git metadata without changing the checkout."""
    return subprocess.check_output(
        ["git", "-C", str(ROOT), *args], text=True
    ).strip()


def module_name(path):
    """Map a package source path to its import name."""
    parts = list(path.relative_to(ROOT).with_suffix("").parts)
    if parts[-1] == "__init__":
        parts.pop()
    return ".".join(parts)


def domain(name):
    """Return the first ShakeLab subpackage or the package root."""
    return ".".join(name.split(".")[:2])


def components(nodes, edges):
    """Return nontrivial strongly connected components (Tarjan)."""
    graph = defaultdict(set)
    for source, target in edges:
        if source != target:
            graph[source].add(target)
    index, low, stack, active, groups = {}, {}, [], set(), []

    def visit(node):
        index[node] = low[node] = len(index)
        stack.append(node)
        active.add(node)
        for other in sorted(graph[node]):
            if other not in index:
                visit(other)
                low[node] = min(low[node], low[other])
            elif other in active:
                low[node] = min(low[node], index[other])
        if low[node] == index[node]:
            group = []
            while True:
                other = stack.pop()
                active.remove(other)
                group.append(other)
                if other == node:
                    break
            if len(group) > 1:
                groups.append(sorted(group))

    for node in sorted(nodes):
        if node not in index:
            visit(node)
    return sorted(groups)


class Imports(ast.NodeVisitor):
    """Collect import statements with lexical execution context."""

    def __init__(self, source, package, modules):
        self.source = source
        self.package = package
        self.modules = modules
        self.context = []
        self.rows = []
        self.dynamic = []

    def scoped(self, node, tag):
        self.context.append(tag)
        self.generic_visit(node)
        self.context.pop()

    def visit_FunctionDef(self, node):
        # Imports in function bodies are deferred. Calls in decorators
        # and default expressions execute in the enclosing context.
        for expr in node.decorator_list + [node.args]:
            self.visit(expr)
        if node.returns:
            self.visit(node.returns)
        self.context.append("function")
        for stmt in node.body:
            self.visit(stmt)
        self.context.pop()

    visit_AsyncFunctionDef = visit_FunctionDef

    def visit_If(self, node):
        test = ast.unparse(node.test)
        self.visit(node.test)
        tag = ("type_checking" if test in (
            "TYPE_CHECKING", "typing.TYPE_CHECKING"
        ) else "conditional")
        self.context.append(tag)
        for stmt in node.body:
            self.visit(stmt)
        self.context.pop()
        self.context.append("conditional")
        for stmt in node.orelse:
            self.visit(stmt)
        self.context.pop()

    def visit_Try(self, node):
        self.scoped(node, "try")

    def record(self, node, target, imported=None):
        full = target + "." + imported if imported else target
        if full in self.modules:
            resolved = full
        elif target in self.modules:
            resolved = target
        else:
            resolved = full if imported else target
        root = resolved.split(".")[0]
        if root == "shakelab":
            kind = "internal" if resolved in self.modules else "unresolved"
        elif root in sys.stdlib_module_names or root == "__future__":
            kind = "stdlib"
        else:
            kind = "external"
        self.rows.append({
            "source": self.source, "line": node.lineno,
            "target": resolved, "kind": kind,
            "context": list(self.context),
            "statement": ast.unparse(node),
        })

    def visit_Import(self, node):
        for alias in node.names:
            self.record(node, alias.name)

    def visit_ImportFrom(self, node):
        target = node.module or ""
        if node.level:
            try:
                target = importlib.util.resolve_name(
                    "." * node.level + target, self.package
                )
            except ImportError:
                target = "<unresolved-relative>"
        for alias in node.names:
            self.record(node, target, alias.name)

    def visit_Call(self, node):
        name = ast.unparse(node.func)
        if (name == "__import__" or name == "import_module"
                or name.endswith(".import_module")):
            self.dynamic.append({
                "source": self.source, "line": node.lineno,
                "context": list(self.context),
                "expression": ast.unparse(node),
            })
        self.generic_visit(node)


def analyze():
    """Build inventory, lexical dependency graphs and audit candidates."""
    paths = sorted((ROOT / "shakelab").rglob("*.py"))
    modules = {module_name(path): path for path in paths}
    rows, dynamic, inventory, errors = [], [], [], []
    for name, path in sorted(modules.items()):
        try:
            with tokenize.open(path) as stream:
                source = stream.read()
            syntax = ast.parse(source, filename=str(path))
        except (SyntaxError, UnicodeError, OSError) as exc:
            errors.append({"file": str(path.relative_to(ROOT)),
                           "error": str(exc)})
            continue
        package = name if path.name == "__init__.py" else (
            name.rpartition(".")[0]
        )
        visitor = Imports(name, package, modules)
        visitor.visit(syntax)
        rows.extend(visitor.rows)
        dynamic.extend(visitor.dynamic)
        exports = any(
            isinstance(n, (ast.Assign, ast.AnnAssign)) and any(
                isinstance(t, ast.Name) and t.id == "__all__"
                for t in (n.targets if isinstance(n, ast.Assign)
                          else [n.target])
            ) for n in syntax.body
        )
        inventory.append({
            "module": name, "path": str(path.relative_to(ROOT)),
            "lines": len(source.splitlines()),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "explicit_all": exports,
            "role_candidate": (
                "package_initializer" if path.name == "__init__.py"
                else "application" if ".shakescenario." in name
                else "cli" if path.stem in ("cli", "__main__")
                else "example_or_validation" if (
                    "example" in path.stem or
                    path.stem.startswith(("test_", "validate_"))
                ) else "scientific_or_support"
            ),
        })

    internal = [x for x in rows if x["kind"] == "internal"]
    runtime = [x for x in internal if "type_checking" not in x["context"]]
    eager = [x for x in runtime if "function" not in x["context"]]
    direct = [x for x in eager if not x["context"]]
    # Package initialization is implicit in Python import semantics.
    # Record separately, not as evidence of explicit architectural cycles.
    implicit = sorted({
        (name, ".".join(name.split(".")[:i]))
        for name in modules for i in range(1, len(name.split(".")))
        if ".".join(name.split(".")[:i]) in modules
    })

    def pairs(items):
        return {(x["source"], x["target"]) for x in items
                if x["source"] != x["target"]}

    cross = defaultdict(list)
    for x in runtime:
        src, dst = domain(x["source"]), domain(x["target"])
        if src != dst:
            cross[src, dst].append(x)
    external = defaultdict(list)
    for x in rows:
        if x["kind"] == "external":
            external[x["target"].split(".")[0]].append(x)
    resources = defaultdict(lambda: {"files": 0, "bytes": 0})
    tracked = git("ls-files", "shakelab").splitlines()
    for rel in tracked:
        path = ROOT / rel
        if path.suffix == ".py" or not path.is_file():
            continue
        key = "/".join(path.relative_to(ROOT).parts[:2])
        resources[key]["files"] += 1
        resources[key]["bytes"] += path.stat().st_size

    return {
        "commit": git("rev-parse", "HEAD"),
        "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "working_tree": git("status", "--short"),
        "python": sys.version,
        "module_count": len(modules),
        "domain_counts": dict(sorted(Counter(
            domain(name) for name in modules
        ).items())),
        "inventory": inventory, "parse_errors": errors,
        "cross_domain_runtime": [
            {"source": k[0], "target": k[1], "imports": v}
            for k, v in sorted(cross.items())
        ],
        "module_scc_direct": components(modules, pairs(direct)),
        "module_scc_eager": components(modules, pairs(eager)),
        "module_scc_runtime": components(modules, pairs(runtime)),
        "domain_scc_runtime": components(
            {domain(n) for n in modules}, set(cross)
        ),
        "implicit_parent_packages": implicit,
        "external_imports": dict(sorted(external.items())),
        "unresolved_internal": [
            x for x in rows if x["kind"] == "unresolved"
        ],
        "dynamic_import_candidates": dynamic,
        "all_imports": rows,
        "tracked_non_python_resources": dict(sorted(resources.items())),
        "limitations": [
            "Lexical contexts, not actual runtime execution or import order.",
            "TYPE_CHECKING aliases and arbitrary conditional expressions "
            "are not resolved; try does not prove optionality.",
            "from-package imports resolve to a submodule when it exists; "
            "re-exports, attributes, and dynamic registries need review.",
            "Implicit package initialization is listed separately.",
            "Domain SCCs may aggregate unrelated paths and do not prove "
            "a module-level cycle.",
            "Explicit __all__ is an audit signal, not API maturity.",
            "External import roots are not necessarily distribution names.",
        ],
    }


if __name__ == "__main__":
    report = analyze()
    print(json.dumps(report, indent=2, ensure_ascii=False))
    if report["parse_errors"]:
        sys.exit(1)
