"""Doxygen input filter for Python files with Google-style docstrings.

Doxygen calls this script with the name of a source file and reads the
filtered source from standard output. Every docstring becomes a Doxygen
comment block:

* ``Args:``, ``Raises:`` and ``Returns:`` entries become ``@param``,
  ``@exception`` and ``@return``.
* ``Note:`` becomes ``@note``.
* ``Examples:`` and ``Usage:`` sections become code blocks.
* Double backquotes (reStructuredText literals) become single backquotes.

The number of lines does not change, so the line numbers that Doxygen shows
match the source file.

Usage (in the Doxyfile)::

    FILTER_PATTERNS = *.py="python3 doc/doxygen/pyfilter.py"
"""

import ast
import re
import sys

SECTION = re.compile(r"^(\s*)(Args|Arguments|Parameters|Returns|Return|Yields|"
                     r"Raises|Examples|Example|Usage|Note|Notes|Warning|"
                     r"Warnings):\s*$")
PARAM = re.compile(r"^(\*{0,2}\w+)\s*(?:\(([^)]*)\))?\s*:\s*(.*)$")
EXCEPTION = re.compile(r"^([\w.]+)\s*:\s*(.*)$")
RETURN = re.compile(r"^([^:]{1,40}?)\s*:\s+(.*)$")
LITERAL = re.compile(r"``([^`]+)``")
PLACEHOLDER = re.compile(r"<(?!/?(?:b|tt|em|i|code|br)>)")
QUOTE = re.compile(r"[rRuU]?(\"\"\"|''')")


def docstringRanges(source):
    """Return (first, last) 0-based line numbers of all docstrings."""
    tree = ast.parse(source)
    ranges = []
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.ClassDef, ast.FunctionDef,
                             ast.AsyncFunctionDef)):
            body = node.body
            if (body and isinstance(body[0], ast.Expr)
                    and isinstance(body[0].value, ast.Constant)
                    and isinstance(body[0].value.value, str)):
                ranges.append((body[0].lineno - 1, body[0].end_lineno - 1))
    return ranges


def prose(text):
    """Turn reStructuredText literals into code spans and escape the ``<``
    of placeholders such as ``<prefix>`` outside code spans."""
    text = LITERAL.sub(r"`\1`", text)
    parts = text.split("`")
    for k in range(0, len(parts), 2):
        parts[k] = PLACEHOLDER.sub(r"\\<", parts[k])
    return "`".join(parts)


def indentOf(line):
    return len(line) - len(line.lstrip())


def convertSection(name, lines, headerIndent):
    """Convert the lines of one section; returns the same number of lines."""
    pad = " " * headerIndent
    out = []

    if name in ("Examples", "Example", "Usage"):
        content = [l for l in lines if l.strip()]
        if not content:
            return [""] * len(lines)
        shift = min(indentOf(l) for l in content)
        last = max(i for i, l in enumerate(lines) if l.strip())
        for i, line in enumerate(lines):
            text = line[shift:] if line.strip() else ""
            out.append(pad + text + (" @endcode" if i == last else ""))
        return out

    entryIndent = None
    for line in lines:
        stripped = line.strip()
        if not stripped:
            out.append("")
            continue
        if entryIndent is None:
            entryIndent = indentOf(line)
        stripped = prose(stripped)
        isEntry = indentOf(line) <= entryIndent

        if isEntry and name in ("Args", "Arguments", "Parameters"):
            m = PARAM.match(stripped)
            if m:
                argName, argType, text = m.groups()
                typeText = f"<tt>{argType}</tt>: " if argType else ""
                out.append(f"{pad}@param {argName.lstrip('*')} {typeText}{text}")
                continue
        elif isEntry and name == "Raises":
            m = EXCEPTION.match(stripped)
            if m:
                out.append(f"{pad}@exception {m.group(1)} {m.group(2)}")
                continue
        elif isEntry and name in ("Returns", "Return", "Yields") and \
                not any(l.lstrip().startswith("@return") for l in out):
            m = RETURN.match(stripped)
            if m and " " not in m.group(1).replace(", ", ","):
                out.append(f"{pad}@return <tt>{m.group(1)}</tt>: {m.group(2)}")
            else:
                out.append(f"{pad}@return {stripped}")
            continue
        out.append(pad + stripped)
    return out


def headerLine(name, indent, lines):
    pad = " " * indent
    if name in ("Examples", "Example", "Usage"):
        lang = "{.py}" if any(">>>" in l for l in lines) else "{.sh}"
        title = "Example" if name == "Example" else name
        return f"{pad}<b>{title}</b> @code{lang}"
    if name in ("Note", "Notes"):
        return f"{pad}@note"
    if name in ("Warning", "Warnings"):
        return f"{pad}@warning"
    return ""


def convertDocstring(lines):
    """Convert the lines of one docstring, keeping the line count."""
    first = lines[0]
    m = QUOTE.search(first)
    lines[0] = first[:m.end()] + "!" + first[m.end():]

    out = []
    i = 0
    n = len(lines)
    while i < n:
        line = lines[i]
        sec = SECTION.match(line) if i > 0 else None
        if not sec:
            out.append(prose(line) if i > 0 else line)
            i += 1
            continue
        indent, name = len(sec.group(1)), sec.group(2)
        j = i + 1
        while j < n:
            nxt = lines[j]
            if nxt.strip() and (indentOf(nxt) <= indent or
                                nxt.strip().startswith(('"""', "'''"))):
                break
            j += 1
        body = lines[i + 1:j]
        # A closing quote on the last body line stays with the docstring.
        out.append(headerLine(name, indent, body))
        out.extend(convertSection(name, body, indent))
        i = j
    return out


def filterSource(source):
    lines = source.split("\n")
    for first, last in docstringRanges(source):
        block = lines[first:last + 1]
        closing = block[-1]
        # Keep the closing quotes on their own: split them off the content.
        q = closing.rstrip()
        quote = q[-3:]
        if len(block) > 1 and q[:-3].strip():
            # Content and closing quotes share the last line.
            block[-1] = q[:-3]
            converted = convertDocstring(block)
            converted[-1] = converted[-1] + " " + quote
        else:
            converted = convertDocstring(block)
        lines[first:last + 1] = converted
    return "\n".join(lines)


def main():
    with open(sys.argv[1], encoding="utf-8") as f:
        source = f.read()
    try:
        sys.stdout.write(filterSource(source))
    except SyntaxError:
        sys.stdout.write(source)


if __name__ == "__main__":
    main()
