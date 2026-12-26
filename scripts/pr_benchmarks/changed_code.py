"""
Find the functions that differ between two commits of pandas.

Python files are compared by syntax tree, so edits to comments, docstrings and
annotations do not count. Cython and C files have no parser here, so they are
compared by text, and a changed function also marks the functions that use it,
up to the ones Python can call.
"""

from __future__ import annotations

import argparse
import ast
from collections import (
    Counter,
    defaultdict,
)
import json
from pathlib import (
    Path,
    PurePosixPath,
)
import re
import subprocess
from typing import (
    TYPE_CHECKING,
    Any,
    TypeVar,
)

if TYPE_CHECKING:
    from collections.abc import Callable

T = TypeVar("T")
LIBS = "pandas/_libs/"
CYTHON_SUFFIXES = (".pyx", ".pxd", ".pxi", ".pxi.in")
C_SUFFIXES = (".c", ".h", ".cpp", ".hpp")

FUNCTION_NODES = (ast.FunctionDef, ast.AsyncFunctionDef)
CYTHON_HEADER = re.compile(
    r"^(?P<indent>[ \t]*)(?:(?:cdef|cpdef)\b(?!\s+(?:class|extern|struct|enum)\b)"
    r"(?:\s+(?:inline\s+)?\([^)]*\))?"  # A tuple as the return type
    r"|(?:async\s+)?def\b)(?:\[[^\]]*\]|[^(=#\[])*?(?P<name>(?:\w|\{\{[^}]*\}\})+)\s*\("
)


def git(repo: str, *args: str) -> str:
    return subprocess.run(
        ["git", "-C", repo, *args], check=True, capture_output=True, text=True
    ).stdout


def read(repo: str, commit: str, path: str) -> str:
    """The file at a commit, or an empty string if it is not there."""
    try:
        return git(repo, "show", f"{commit}:{path}")
    except subprocess.CalledProcessError:
        return ""


def read_all(repo: str, commit: str, folder: str) -> dict[str, str]:
    """All source files in a folder at a commit, except the tests."""
    suffixes = (".py", "/meson.build", *CYTHON_SUFFIXES, *C_SUFFIXES)
    paths = [
        path
        for path in git(repo, "ls-tree", "-r", "--name-only", commit, folder).split(
            "\n"
        )
        if path.endswith(suffixes) and "/tests/" not in path
    ]
    # One process for all of them, because there are hundreds
    output = subprocess.run(
        ["git", "-C", repo, "cat-file", "--batch"],
        input="".join(f"{commit}:{path}\n" for path in paths).encode(),
        check=True,
        capture_output=True,
    ).stdout
    files, start = {}, 0
    for path in paths:
        end = output.index(b"\n", start)
        size = int(output[start:end].split()[-1])
        files[path] = output[end + 1 : end + 1 + size].decode()
        start = end + size + 2
    return files


class _Strip(ast.NodeTransformer):
    """Drop what has no effect on speed: docstrings and annotations."""

    def _function(self, node: Any) -> ast.AST:
        self.generic_visit(node)
        node.returns = None
        args = node.args
        for arg in (
            *args.posonlyargs,
            *args.args,
            *args.kwonlyargs,
            args.vararg,
            args.kwarg,
        ):
            if arg is not None:
                arg.annotation = None
        if ast.get_docstring(node, clean=False) is not None:
            node.body = node.body[1:] or [ast.Pass()]
        return node

    def visit_AnnAssign(self, node: ast.AnnAssign) -> ast.Assign | None:
        self.generic_visit(node)
        if node.value is None:
            return None
        return ast.Assign(targets=[node.target], value=node.value)

    visit_FunctionDef = _function
    visit_AsyncFunctionDef = _function


class PythonParts:
    """What a Python file defines, by qualified name."""

    def __init__(self, source: str) -> None:
        self.functions: dict[str, ast.AST] = {}
        # Constants, imported names and class decorators
        self.values: dict[str, str] = defaultdict(str)
        # What the value of each constant mentions
        self.sources: dict[str, set[str]] = defaultdict(set)
        self.bases: dict[str, str] = {}
        self._walk(_Strip().visit(ast.parse(source)).body, "")

    def _walk(self, body: list[ast.stmt], prefix: str) -> None:
        for node in body:
            if isinstance(node, FUNCTION_NODES):
                # Overloads and property setters share a name: keep them all.
                name = prefix + node.name
                if name in self.functions:
                    both: list[Any] = [self.functions[name], node]
                    self.functions[name] = ast.Module(body=both, type_ignores=[])
                else:
                    self.functions[name] = node
            elif isinstance(node, ast.ClassDef):
                name = prefix + node.name
                self.bases[name] = ast.dump(
                    ast.Call(ast.Name("class"), node.bases, node.keywords)
                )
                self.values[name] += ast.dump(ast.Tuple(node.decorator_list))
                self._walk(node.body, f"{name}.")
            elif isinstance(node, (ast.Import, ast.ImportFrom)):
                origin = ""
                if isinstance(node, ast.ImportFrom):
                    origin = f"{node.level}{node.module}"
                for alias in node.names:
                    name = alias.asname or alias.name.split(".")[0]
                    self.values[prefix + name] += f"{origin} {alias.name};"
            elif isinstance(node, (ast.Assign, ast.AugAssign, ast.AnnAssign)):
                if node.value is None:
                    continue
                targets = (
                    node.targets if isinstance(node, ast.Assign) else [node.target]
                )
                for target in targets:
                    for leaf in ast.walk(target):
                        if isinstance(leaf, ast.Name):
                            self.values[prefix + leaf.id] += ast.dump(node.value)
                            self.sources[prefix + leaf.id] |= _names(node.value)
            elif isinstance(node, (ast.If, ast.Try, ast.With)):
                # What only type checkers import has no effect on speed.
                if not (
                    isinstance(node, ast.If) and "TYPE_CHECKING" in _names(node.test)
                ):
                    self._walk(node.body, prefix)
                for handler in getattr(node, "handlers", ()):
                    self._walk(handler.body, prefix)
                self._walk(getattr(node, "orelse", []), prefix)
                self._walk(getattr(node, "finalbody", []), prefix)


def _names(node: ast.AST) -> set[str]:
    """All names and attributes that a piece of code mentions."""
    return {
        leaf.id if isinstance(leaf, ast.Name) else leaf.attr
        for leaf in ast.walk(node)
        if isinstance(leaf, (ast.Name, ast.Attribute))
    }


def _words(source: str) -> set[str]:
    """All names that Python code can use to call something."""
    tree = _Strip().visit(ast.parse(source))
    words = _names(tree)
    for node in ast.walk(tree):
        if isinstance(node, (ast.Import, ast.ImportFrom)):
            words |= {alias.name.rpartition(".")[2] for alias in node.names}
        elif isinstance(node, ast.Constant) and isinstance(node.value, str):
            # For getattr, or a table of function names
            if node.value.isidentifier():
                words.add(node.value)
    return words


def changed_python(old: str, new: str) -> tuple[set[str], dict[str, list[str]]]:
    """
    The functions in ``new`` that a change can reach.

    Returns
    -------
    set
        Qualified names of functions in this file.
    dict
        Classes that now inherit something else, with the names of the methods that
        this is about. An empty list stands for all methods.
    """
    changed, _, inherited = _compare_python(PythonParts(old), PythonParts(new))
    return changed, inherited


def changed_benchmarks(old: str, new: str) -> set[str]:
    """
    The functions in a benchmark file that a change can reach.

    asv reads values such as ``params``, so no method has to mention them.
    """
    after = PythonParts(new)
    changed, values, _ = _compare_python(PythonParts(old), after)
    classes = {name.rpartition(".")[0] for name in values} | values
    classes &= after.bases.keys()
    todo = classes
    while todo:  # Classes that inherit the value
        named = re.compile("|".join(rf"id='{re.escape(name)}'" for name in todo))
        todo = {k for k, v in after.bases.items() if named.search(v)} - classes
        classes |= todo
    methods = tuple(f"{name}." for name in classes)
    return changed | {name for name in after.functions if name.startswith(methods)}


def _compare_python(
    before: PythonParts, after: PythonParts
) -> tuple[set[str], set[str], dict[str, list[str]]]:
    """The changed functions, changed values, and classes that inherit differently."""
    changed = {
        name
        for name, node in after.functions.items()
        if name not in before.functions
        or ast.dump(node) != ast.dump(before.functions[name])
    }
    removed = before.functions.keys() - after.functions.keys()
    inherited: dict[str, list[str]] = defaultdict(list)
    for name in sorted(removed):
        owner, _, method = name.rpartition(".")
        if owner in after.bases:
            inherited[owner].append(method)

    # A new name at the top level needs no attention: what uses it has changed as
    # well. In a class, it can replace what the class inherited.
    values = {
        name
        for name in before.values.keys() | after.values.keys()
        if before.values.get(name) != after.values.get(name)
        and (name in before.values or name.rpartition(".")[0] in before.bases)
    }
    for name in sorted(values):
        owner, _, attribute = name.rpartition(".")
        if owner not in after.bases or attribute == "__doc__":
            continue
        if attribute.startswith("__"):  # Such as __slots__
            values.add(owner)
        elif after.sources.get(name):  # It may be another name of a function
            inherited[owner].append(attribute)
    for name, bases in before.bases.items():
        if name in after.bases and after.bases[name] != bases:
            values.add(name)
            inherited[name] = []
    # Constants that are made from something that changed
    todo = values | removed | changed
    while todo:
        bare = {name.rpartition(".")[2] for name in todo}
        todo = {k for k, v in after.sources.items() if v & bare} - values
        values |= todo
    classes = tuple(f"{name}." for name in values if name in after.bases)
    names = {name.rpartition(".")[2] for name in values | removed}
    names = {name for name in names if not name.startswith("__")}
    for name, node in after.functions.items():
        if name.startswith(classes) or (names and _names(node) & names):
            changed.add(name)
    changed |= values & after.functions.keys()
    return changed, values, dict(inherited)


def _statement_names(text: str) -> list[str]:
    """The names that a Cython statement outside a function declares."""
    if match := re.match(r"(?:from\s+\S+\s+)?c?import\s+(.*)", text, re.S):
        parts = re.sub(r"[()]", " ", match[1]).split(",")
        return [part.split()[-1].split(".")[0] for part in parts if part.strip()]
    if match := re.match(r"(?:cdef\s+)?class\s+(\w+)", text):
        return [match[1]]
    if text.startswith(("cdef extern", "@", "#", "if ", "else", "elif ", "try")):
        return []
    if match := re.match(r"[^=(]*\(\s*\*\s*(\w+)", text):  # A function pointer
        return [match[1]]
    if match := re.match(r"[^=(]*?(\w+)\s*(?:\"[^\"]*\"\s*)?\(", text):
        return [match[1]]
    found = []
    for part in re.sub(r"\[[^]]*\]|=\s*[({].*", "", text, flags=re.S).split(","):
        words = re.findall(r"\w+", part.split("=")[0])
        found += words[-1:]
    return [name for name in found if name not in ("cdef", "pass")]


class CythonParts:
    """What a Cython file defines, without comments and docstrings."""

    def __init__(self, source: str) -> None:
        self.functions: dict[str, str] = defaultdict(str)
        # Other statements, by the names they declare
        self.values: dict[str, str] = defaultdict(str)
        self.classes: dict[str, str] = {}
        self.nameless: Counter[str] = Counter()
        self.is_template = "{{" in source

        # Docstrings do not change speed, and their text can start at any column.
        source = re.sub(r'("""|\'\'\').*?\1', '""', source, flags=re.DOTALL)
        lines = [self._clean(line) for line in source.splitlines()]
        lines = [line for line in lines if line]
        decorators: list[str] = []
        block = None  # The indent, name and kind of a struct, enum or fused type
        i = 0
        while i < len(lines):
            line = lines[i]
            i += 1
            indent = self._indent(line)
            if match := CYTHON_HEADER.match(line):
                body = [*decorators, line]
                while i < len(lines) and (
                    self._indent(lines[i]) > indent or lines[i].lstrip()[0] in ")#{"
                ):
                    body.append(lines[i])
                    i += 1
                self.functions[match["name"]] += "\n".join(body) + "\n"
                decorators = []
                continue
            while self._is_open(line):
                if i == len(lines):
                    break
                line += "\n" + lines[i]
                i += 1
            if line.lstrip().startswith("@"):
                decorators.append(line)
                continue
            if block and indent > block[0]:
                self.values[block[1]] += line
                if block[2] != "fused":
                    # Functions can use a member without the name of the type.
                    for name in _statement_names(line.strip()):
                        self.values[name] += line
                continue
            block = None
            text = line.strip()
            if match := re.match(
                r"(?:cdef|ctypedef)\s+(?:public\s+|packed\s+)*"
                r"(struct|union|enum|fused)\s+(\w+)",
                text,
            ):
                block = indent, match[2], match[1]
            self._add(text, decorators)
            decorators = []

    @staticmethod
    def _clean(line: str) -> str:
        if re.match(r"#\s*(?:cython|distutils)\s*:", line):
            return line.rstrip()
        return re.sub(r"\s#.*$|^#.*$", "", line).rstrip().expandtabs()

    def _is_open(self, line: str) -> bool:
        """Whether a statement goes on in the next line."""
        if self.is_template:
            line = re.sub(r"\{\{|\}\}", "", line)
        return sum(map(line.count, "([{")) > sum(map(line.count, ")]}"))

    @staticmethod
    def _indent(line: str) -> int:
        return len(line) - len(line.lstrip())

    def _add(self, text: str, decorators: list[str]) -> None:
        if not re.search(r"\w", text):
            return
        names = _statement_names(text)
        if match := re.match(r"(?:cdef\s+)?class\s+(\w+)", text):
            self.classes[match[1]] = "\n".join([*decorators, text])
        is_import = re.match(r"(?:from\s+\S+\s+)?c?import\s", text)
        if not names or (self.is_template and not is_import):
            self.nameless["\n".join([*decorators, text])] += 1
        for name in names:
            # Other names in the same import do not matter.
            origin = text.split("import", maxsplit=1)[0] if is_import else text
            self.values[name] += origin + "\n"


def changed_cython(old: str, new: str) -> set[str]:
    """Names that a change to a Cython file affects, before looking at their users."""
    before, after = CythonParts(old), CythonParts(new)
    lost = before.nameless - after.nameless
    added = after.nameless - before.nameless
    if (
        lost
        or any(before.is_template or text.startswith("#") for text in added)
        or any(after.classes.get(k, v) != v for k, v in before.classes.items())
    ):
        # It cannot be told what this affects, so it is everything in the file.
        return set(after.functions)
    changed = {k for k, v in after.functions.items() if before.functions.get(k) != v}
    changed |= before.functions.keys() - after.functions.keys()
    values = {k for k, v in before.values.items() if after.values.get(k) != v}
    # Operators can be assigned: __rand__ = __and__
    values |= {k for k in after.values.keys() - before.values.keys() if k[:2] == "__"}
    return changed | (values - {"__all__", "__doc__", "__module__", "__slots__"})


def name_pattern(name: str) -> str:
    """A pattern for a function name, with template fields as wildcards."""
    return re.sub(r"\{\{[^}]*\}\}", r"\\w*", name)


class CythonSources:
    """The compiled sources of one commit, and which functions use which."""

    def __init__(self, repo: str, commit: str) -> None:
        files = read_all(repo, commit, "pandas/")
        libs = {k: v for k, v in files.items() if k.startswith(LIBS)}
        self.text = {k: v for k, v in libs.items() if k.endswith(CYTHON_SUFFIXES)}
        parts = {path: CythonParts(text) for path, text in self.text.items()}
        self.functions = {path: part.functions for path, part in parts.items()}
        self.values = {path: part.values for path, part in parts.items()}
        self.c_text = {k: v for k, v in libs.items() if k.endswith(C_SUFFIXES)}
        self.meson = {k: v for k, v in libs.items() if k.endswith("/meson.build")}
        # What the Python code of pandas mentions, to tell what it may call
        self.python_words = {
            word
            for path, text in files.items()
            if path.endswith(".py")
            for word in _words(text)
        }
        self._modules: dict[str, set[str]] = {}

    def modules(self, path: str) -> set[str]:
        """The extension modules a file is compiled into."""
        if path not in self._modules:
            self._modules[path] = self._find_modules(path)
        return self._modules[path]

    def _find_modules(self, path: str) -> set[str]:
        name = PurePosixPath(path).name.removesuffix(".in")
        if name.endswith(".pxi"):
            including = re.compile(rf'^\s*include\s+"{re.escape(name)}"', re.M)
            return {
                self.module(p)
                for p, text in self.text.items()
                if including.search(text)
            }
        return {self.module(path)}

    @staticmethod
    def module(path: str) -> str:
        return re.sub(r"\.(pyx|pxd)$", "", path).replace("/", ".")

    def users(self, module: str, name: str) -> list[str]:
        """
        Files that may use a function.

        These are its module, files that import it, and files that import something
        else from its module and use an attribute with this name. That can be a method
        of an imported class.
        """
        short = module.rsplit(".", 1)[1]
        names = re.compile(
            rf"^\s*from\s+[\w.]*\b{short}\s+c?import\s*(\([^)]*\)|[^\n]*)", re.M
        )
        whole = re.compile(
            rf"^\s*(?:from\s+[\w.]+\s+)?c?import\s*(?:[\w.]+\.{short}\b"
            rf"|\([^)]*\b{short}\b|[^\n(]*\b{short}\b)",
            re.M,
        )
        uses = re.compile(rf"\b{name}\b")

        def imports(text: str) -> bool:
            if any(uses.search(m[1]) for m in names.finditer(text)):
                return True
            if not names.search(text) and not whole.search(text):
                return False
            return re.search(rf"\.{name}\b", text) is not None

        return [
            path
            for path, text in self.text.items()
            if module in self.modules(path) or imports(text)
        ]

    def affected_c(self, path: str) -> set[str]:
        """The C files that a changed C file is a part of or is used by."""
        includes = {
            p: set(re.findall(r'^\s*#\s*include\s+"(?:[^"]*/)?([^"/]+)"', text, re.M))
            for p, text in self.c_text.items()
        }
        seen, todo = {path}, [path]
        while todo:
            file = PurePosixPath(todo.pop())
            for other in self.c_text.keys() - seen:
                header = PurePosixPath(other)
                # moments_sse2.cpp has what moments.h declares.
                declares = (
                    file.suffix in (".c", ".cpp")
                    and header.suffix in (".h", ".hpp")
                    and file.stem.startswith(header.stem)
                    and header.name in includes.get(str(file), ())
                )
                if declares or file.name in includes[other]:
                    seen.add(other)
                    todo.append(other)
        return seen

    def c_users(self, path: str) -> tuple[set[tuple[str, str]], set[str]]:
        """Cython names that lead to a C file, and modules that are built from it."""
        files = self.affected_c(path)
        for attempt in range(2):
            names = {
                (module, name)
                for file in files
                if file.endswith((".h", ".hpp"))
                for user, name in self.externs(PurePosixPath(file).name)
                for module in self.modules(user)
            }
            built = self._built_from({PurePosixPath(file).name for file in files})
            if names or built or attempt:
                break
            # Nothing declares it, so it is a helper of the files next to it.
            folder = PurePosixPath(path).parent
            near = {p for p in self.c_text if PurePosixPath(p).parent == folder}
            files = set().union(files, *(self.affected_c(p) for p in near))
        return names, built

    def _built_from(self, files: set[str]) -> set[str]:
        entry = re.compile(r"'(\w+)':\s*\{\s*'sources':\s*\[([^\]]*)\]")
        return {
            f"{path.removesuffix('/meson.build')}/{match[1]}".replace("/", ".")
            for path, text in self.meson.items()
            for match in entry.finditer(text)
            if files
            & {PurePosixPath(f).name for f in re.findall(r"'([^']+)'", match[2])}
        }

    def externs(self, header: str) -> list[tuple[str, str]]:
        """Names each file declares from a C header with this file name."""
        found = []
        block = re.compile(
            rf'^cdef extern from "(?:[^"]*/)?{re.escape(header)}"[^\n]*\n'
            r"((?:[ \t]+[^\n]*\n|\s*\n)*)",
            re.M,
        )
        for path, text in self.text.items():
            for match in block.finditer(text):
                found += [(path, n) for n in re.findall(r"(\w+)\s*\(", match[1])]
        return found

    def python_calls(self, module: str, name: str) -> bool:
        """Whether this is a ``def`` function that Python code mentions."""
        if name not in self.python_words and not any(
            re.fullmatch(name, word) for word in self.python_words if "\\" in name
        ):
            return False
        return any(
            re.search(r"^\s*def\b", body, re.M)
            for path, functions in self.functions.items()
            if module in self.modules(path)
            for other, body in functions.items()
            if re.fullmatch(name, other)
        )

    def unseen(self, reached: dict[str, set[str]]) -> list[str]:
        """
        Modules with a changed operator or property.

        Python runs those without a call that the benchmark watcher can see.
        """
        header = re.compile(
            r"^[ \t]*@(?:property|cache_readonly)\s+(?:cp)?def\s+(?:\w+\s+)?(\w+)", re.M
        )
        found = set()
        for path, text in self.text.items():
            hidden = {"__init__", "__cinit__", "__new__"}
            properties = set(header.findall(text))
            for module in self.modules(path):
                names = reached.get(module, set()) - hidden
                if names & properties or any(n.startswith("__") for n in names):
                    found.add(module)
        return sorted(found)

    def reach(
        self, start: set[tuple[str, str]], stopped: set[str]
    ) -> dict[str, set[str]]:
        """
        Name patterns by module, for all functions that lead to ``start``.

        ``stopped`` collects the functions whose callers in Cython are left out.
        """
        todo, seen = list(start), set(start)
        result: dict[str, set[str]] = defaultdict(set)
        while todo:
            module, name = todo.pop()
            result[module].add(name)
            if name.startswith("__"):
                continue
            uses = re.compile(rf"\b{name}\b")
            callers = [
                (path, other)
                for path in self.users(module, name)
                for other, body in self.functions[path].items()
                if name_pattern(other) != name and uses.search(body)
            ]
            # Operators can be made by a function: __add__ = _make_operator("+")
            operators = [
                (path, other)
                for path in self.users(module, name)
                for other, text in self.values[path].items()
                if other.startswith("__") and uses.search(text)
            ]
            if self.python_calls(module, name):
                # Python calls it, so the watcher sees the calls that matter most.
                # Going on would mark most of the time zone code.
                if callers:
                    stopped.add(name)
                callers = []
            for path, other in callers + operators:
                for target in self.modules(path):
                    item = (target, name_pattern(other))
                    if item not in seen:
                        seen.add(item)
                        todo.append(item)
        return result


def changed_code(repo: str, base: str, head: str) -> dict[str, Any]:
    """
    The functions changed between two commits.

    Returns
    -------
    dict
        ``python`` and ``benchmarks`` map files to qualified function names, and
        ``cython`` maps modules to patterns of function names. ``inherited`` maps
        files to classes and the methods that they now get from somewhere else.
        ``unseen`` lists the modules with changed functions that Python can run
        without calling them. ``stopped`` lists functions that Cython code calls too,
        which is not followed.
    """
    python, benchmarks, inherited = {}, {}, {}
    start: set[tuple[str, str]] = set()
    whole: set[str] = set()
    sources = None

    def compare(path: str, function: Callable[[str, str], T]) -> T:
        return function(read(repo, base, path), read(repo, head, path))

    diff = git(repo, "diff", "--name-only", "--no-renames", base, head)
    for path in diff.splitlines():
        if path.startswith("asv_bench/benchmarks/") and path.endswith(".py"):
            names = compare(path, changed_benchmarks)
            if names:
                benchmarks[path.removeprefix("asv_bench/benchmarks/")] = sorted(names)
        elif path.startswith("pandas/tests/"):
            continue
        elif path.startswith("pandas/") and path.endswith(".py"):
            names, classes = compare(path, changed_python)
            if names:
                python[path] = sorted(names)
            if classes:
                inherited[path] = classes
        elif path.startswith(LIBS) and path.endswith(CYTHON_SUFFIXES + C_SUFFIXES):
            sources = sources or CythonSources(repo, head)
            if path.endswith(C_SUFFIXES):
                users, built = sources.c_users(path)
                start |= users
                whole |= built
            else:
                for name in compare(path, changed_cython):
                    pattern = name_pattern(name)
                    start |= {(m, pattern) for m in sources.modules(path)}
    stopped: set[str] = set()
    cython = sources.reach(start, stopped) if sources else {}
    for module in whole:
        cython[module].add(".*")
    return {
        "python": python,
        "benchmarks": benchmarks,
        "inherited": inherited,
        "cython": {k: sorted(v) for k, v in sorted(cython.items())},
        "unseen": sources.unseen(cython) if sources else [],
        "stopped": sorted(stopped),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True, help="clone with both commits")
    parser.add_argument("--base", required=True)
    parser.add_argument("--head", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    changed = changed_code(args.repo, args.base, args.head)
    Path(args.out).write_text(json.dumps(changed, indent=1))


if __name__ == "__main__":
    main()
