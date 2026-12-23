#!/usr/bin/env python3
"""Write the manual of the rules in docs/reference, from the #: comments of the rule files.

Usage: python local/src/make_docs.py [--check]

--check writes nothing, and fails if the manual is out of date.
Needs Snakemolt. The files read are the Snakefile, those it includes, and Snakefile_DGE.smk.
"""
import argparse
import re
import sys
from pathlib import Path

try:
    from snakemolt import docs
    from snakemolt.project import Project
except ImportError:
    sys.exit("Snakemolt is not installed in this environment: https://github.com/molinerisLab/snakemolt")


class Repository(Project):
    """A project with its rules in local/rules, instead of workflow/rules."""

    @property
    def workflow_dir(self):
        return self.root / "local"


def rule_files(project):
    snakefile = project.rules_dir / "Snakefile"
    included = re.findall(r'^\s*include:\s*"[^"]*/([^"/]+\.smk)"', snakefile.read_text(), re.M)
    return [snakefile] + [project.rules_dir / name for name in sorted({*included, "Snakefile_DGE.smk"})]


parser = argparse.ArgumentParser(description="Write the manual of the rules in docs/reference.")
parser.add_argument("--check", action="store_true", help="only check that the manual is up to date")
check = parser.parse_args().check

docs.source_files = rule_files
project = Repository(Path(__file__).resolve().parents[2])
report = docs.check(project) if check else docs.build(project)

for finding in report.errors:
    print(f"{finding.where}: {finding.message.split(' (or list')[0]}")
for page in report.stale:
    print(page)
print(f"{len(report.pages)} pages, {len(report.errors)} rules or comments to fix, ", end="")
print(f"{len(report.stale)} pages out of date" if check else f"{len(report.written) + len(report.removed)} pages changed")
sys.exit(1 if report.stale else 0)
