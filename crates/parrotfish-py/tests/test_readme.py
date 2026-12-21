"""The example in README.md, PyPI's page: it runs as printed and gives the numbers it says.

The release workflow also runs this file alone, on the installed wheel and source distribution.
"""

import re
from pathlib import Path

import pytest

README = Path(__file__).resolve().parents[1] / "README.md"


def test_example(capsys: pytest.CaptureFixture[str]) -> None:
    (example,) = re.findall(r"```python\n(.*?)```", README.read_text(encoding="utf-8"), re.S)
    exec(compile(example, str(README), "exec"), {})
    linf, k, rn_max = map(float, capsys.readouterr().out.splitlines()[0].split())
    assert (round(linf, 2), round(k, 3), round(rn_max, 3)) == (58.34, 0.529, 0.650)
