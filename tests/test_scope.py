from validation.checklist import audit


def test_master_scope_and_frozen_controls():
    result = audit()
    assert result["requirements"] >= 188
    assert result["frozen_files"] >= 20
