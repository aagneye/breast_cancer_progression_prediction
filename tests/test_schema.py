from pfs99 import schema


def test_train_has_the_documented_295_columns():
    assert len(schema.TRAIN_COLUMNS) == 295
    assert len(set(schema.TRAIN_COLUMNS)) == 295


def test_documented_gaps_in_masked_indices_are_respected():
    assert "SAEHLG_13" not in schema.TRAIN_COLUMNS
    assert "SAEHLG_22" not in schema.TRAIN_COLUMNS
    assert "CMATC_65" not in schema.TRAIN_COLUMNS
    assert "CMATC_70" in schema.TRAIN_COLUMNS
