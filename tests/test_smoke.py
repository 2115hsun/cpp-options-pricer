"""Phase 0 checks: the C++ module builds and both packages import."""

import pricer
import pricer_ref



def test_versions_match():
    assert pricer.__version__ == pricer_ref.__version__
