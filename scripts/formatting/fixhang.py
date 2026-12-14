#!/usr/bin/env python3
"""Restore the Jem/Jive "hanging parameter list" layout after astyle.

Jive writes long declarations and definitions as

    void Foo::bar          <- head line
                           <- blank line
      ( int    a,          <- '(' indented two spaces past the head
        double b ) :

        member_ ( a )      <- initializers four spaces past the head

    {                      <- body brace at the head's indentation

astyle cannot express this and pulls the block two spaces to the left.
This script shifts each such block back, leaving everything else alone.
"""

import re
import sys

MAX_BLOCK = 60


def indent_of(line):
    return len(line) - len(line.lstrip(' '))


def is_head(line):
    s = line.strip()
    if not s or s.startswith(('//', '/*', '*', '#')):
        return False
    return not s.endswith((';', '{', '}', ',', '(', ':', '=', '+', '-',
                           '*/', '&&', '||'))


def fix(lines):
    out = list(lines)
    i = 2
    n = len(out)
    while i < n:
        line = out[i]
        if (line.lstrip().startswith('(') and out[i - 1].strip() == ''
                and is_head(out[i - 2])):
            head = indent_of(out[i - 2])
            delta = head + 2 - indent_of(line)
            end = None
            for j in range(i, min(n, i + MAX_BLOCK)):
                s = out[j].strip()
                if j > i and s in ('{', '{}') and indent_of(out[j]) <= head + 2:
                    end = j          # exclusive: body brace
                    break
                if s.endswith(';'):
                    end = j + 1      # inclusive: end of declaration
                    break
            if end is not None and delta != 0:
                for k in range(i, end):
                    if out[k].strip():
                        if delta > 0:
                            out[k] = ' ' * delta + out[k]
                        else:
                            cut = min(-delta, indent_of(out[k]))
                            out[k] = out[k][cut:]
                # A '{' body brace must sit at the head's indentation.
                if end < n and out[end].strip() in ('{', '{}'):
                    out[end] = ' ' * head + out[end].strip() + '\n'
            if end is not None:
                i = end
        i += 1
    return out


def main():
    for path in sys.argv[1:]:
        with open(path) as f:
            lines = f.readlines()
        new = fix(lines)
        if new != lines:
            with open(path, 'w') as f:
                f.writelines(new)


if __name__ == '__main__':
    main()
