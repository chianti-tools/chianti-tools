#!/usr/bin/env python3
"""Read the release identity without importing chianti_tools or dependencies."""
import ast
import re
from pathlib import Path


def release_version(root=None):
    root = Path(root) if root is not None else Path(__file__).resolve().parents[2]
    text = (root / 'pyproject.toml').read_text(encoding='utf-8')
    project = re.search(r'^\[project\]\s*\n(.*?)(?=^\[|\Z)', text, re.M | re.S)
    if project is None:
        raise ValueError('Missing [project] in pyproject.toml')
    versions = re.findall(r'^version\s*=\s*["\']([^"\']+)["\']\s*(?:#.*)?$', project.group(1), re.M)
    tree = ast.parse((root / 'src/chianti_tools/__init__.py').read_text(encoding='utf-8'))
    declared = [ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
                and any(isinstance(t, ast.Name) and t.id == '__version__' for t in n.targets)]
    if len(versions) != 1 or declared != versions:
        raise ValueError(f'Inconsistent release versions: metadata={versions}, package={declared}')
    return versions[0]


if __name__ == '__main__':
    print(release_version())
