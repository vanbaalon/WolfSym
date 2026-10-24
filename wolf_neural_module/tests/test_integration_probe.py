import pytest
from wolfsymb_neural import kernel
from wolfsymb_neural.search.native import available
from wolfsymb_neural.learning.integration_probe import probe


@pytest.mark.skipif(not available() or not hasattr(kernel.ws._core,'apply_action'),reason='both native interfaces required')
def test_parent_integration_contract_has_explicit_behavioral_evidence():
    report=probe()
    assert not report['searches_consolidated'] and not report['production_promoted']
    repeated=next(c for c in report['checks'] if c['name']=='all_equal_occurrences')
    assert repeated['parent_leaf_count']>=repeated['module_leaf_count']
    assert all('contract_matches' in c for c in report['checks'])
