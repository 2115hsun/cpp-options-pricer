"""Phase 0 checks: the C++ module builds and both packages import."""

import pricer
import pricer_ref


def test_cpp_module_runs():
    assert pricer.add(1, 2) == 3


def test_keyword_arguments():
    assert pricer.add(a=1.5, b=2.5) == 4.0


def test_versions_match():
    assert pricer.__version__ == pricer_ref.__version__
