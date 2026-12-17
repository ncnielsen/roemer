#!/usr/bin/env python3
"""Set values in a FUKA configuration file (Boost property-tree INFO format).

    edit_info.py FILE path.to.key=value [path.to.key=value ...]

e.g.  edit_info.py initial_bns.info binary.distance=30.47712 binary.ns1.madm=1.35
A key that is missing in an existing block is added at the end of the block; a missing block
is added at the end of its parent. Comments (';' to the end of the line) are kept. The file is
rewritten in place; the original is kept as FILE.orig the first time.
"""
import os
import shutil
import sys


def parse(lines):
    """Return a list of (kind, depth, name, value, line_index); kind in key/open/close."""
    out, stack, i = [], [], 0
    while i < len(lines):
        raw = lines[i].split(';', 1)[0].strip()
        if not raw:
            i += 1
            continue
        if raw == '{':
            i += 1
            continue
        if raw == '}':
            out.append(('close', len(stack), '/'.join(stack), None, i))
            stack.pop()
            i += 1
            continue
        parts = raw.split(None, 1)
        # a block: "name" followed by "{" on the next non-empty line (or "name {")
        j = i + 1
        while j < len(lines) and not lines[j].split(';', 1)[0].strip():
            j += 1
        opens_next = j < len(lines) and lines[j].split(';', 1)[0].strip() == '{'
        if (len(parts) == 1 and opens_next) or (len(parts) == 2 and parts[1] == '{'):
            stack.append(parts[0])
            out.append(('open', len(stack), '/'.join(stack), None, i))
            i = j + 1 if opens_next else i + 1
            continue
        out.append(('key', len(stack), '/'.join(stack + [parts[0]]),
                    parts[1] if len(parts) > 1 else '', i))
        i += 1
    if stack:
        raise SystemExit(f'unbalanced braces: still open {stack}')
    return out


def set_value(lines, path, value):
    items = parse(lines)
    keypath = path.replace('.', '/')
    block = '/'.join(keypath.split('/')[:-1])
    key = keypath.split('/')[-1]
    for kind, depth, name, _, idx in items:
        if kind == 'key' and name == keypath:
            line = lines[idx]
            indent = line[:len(line) - len(line.lstrip())]
            comment = ''
            if ';' in line:
                comment = '  ;' + line.split(';', 1)[1].rstrip('\n')
            lines[idx] = f'{indent}{key} {value}{comment}\n'
            return lines
    depth = block.count('/') + 1 if block else 0
    if block:
        for kind, d, name, _, idx in items:
            if kind == 'close' and name == block:
                lines.insert(idx, '    ' * depth + f'{key} {value}\n')
                return lines
        # block missing: create it inside its parent (recursively)
        parent = '/'.join(block.split('/')[:-1])
        bname = block.split('/')[-1]
        pd = depth - 1
        new = ['    ' * pd + f'{bname}\n', '    ' * pd + '{\n',
               '    ' * depth + f'{key} {value}\n', '    ' * pd + '}\n']
        if parent:
            lines = set_value(lines, parent.replace('/', '.') + '.__placeholder__', '0')
            items = parse(lines)
            for kind, d, name, _, idx in items:
                if kind == 'key' and name == parent + '/__placeholder__':
                    lines[idx:idx + 1] = new
                    return lines
        lines.extend(new)
        return lines
    lines.append(f'{key} {value}\n')
    return lines


def main():
    if len(sys.argv) < 3:
        raise SystemExit(__doc__)
    fname = sys.argv[1]
    if not os.path.exists(fname + '.orig'):
        shutil.copy(fname, fname + '.orig')
    lines = open(fname).readlines()
    for arg in sys.argv[2:]:
        path, value = arg.split('=', 1)
        lines = set_value(lines, path, value)
        print(f'{fname}: {path} = {value}')
    parse(lines)  # check
    open(fname, 'w').writelines(lines)


if __name__ == '__main__':
    main()
