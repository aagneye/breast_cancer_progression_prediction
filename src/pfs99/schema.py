"""Column names from the competition's data description.

Masked families are only ever treated as numbered codes: every index in a family goes
through the same code path. No index is given a clinical meaning (host ruling on rule 13c).
"""


def _idx(prefix, last, absent=()):
    return [f"{prefix}{i}" for i in range(1, last + 1) if i not in absent]


METALOC = _idx("METALOC", 6)
RECSTATUS = _idx("RECSTATUS", 3)
THERAPY = _idx("THERAPY", 5)
COUNT_FAMILIES = {
    "SAECOUNT": _idx("SAESOC_", 17) + _idx("SAEHLG_", 41, absent=(13, 22)),
    "CTCCOUNT": _idx("CTCSOC_", 17) + _idx("CTCHLG_", 25),
    "MHCOUNT": _idx("MHSOC_", 24) + _idx("MHHLG_", 72),
    "CMCOUNT": _idx("CMATC_", 70, absent=(65,)),
}
FEATURE_COLUMNS = (
    ["USUBJID", "STUDYTYPE", "ETHNIC", "MENOSTAT", "AGEGROUP", "STAGEINIT", "STAGEBSL",
     "STAGEINITDAY", "META", "LOC"]
    + METALOC + RECSTATUS + ["HISTGRAD", "AEACNRIB"]
    + [c for count, cols in COUNT_FAMILIES.items() for c in [count, *cols]]
    + THERAPY
)
TARGETS = ["PROGRESS", "PROGRESSDAY"]
TRAIN_COLUMNS = FEATURE_COLUMNS + TARGETS

TABLES = {
    "VS": ["VSTESTDAY", "HRTRATE", "DIABP", "SYSBP", "WEIGHT", "HEIGHT"],
    "ECOG": ["ECOGDAY", "ECOG"],
    "ECG": ["ECGDAY", "QTCFTIME", "QTINTERV", "QTINTERCAT", "QRSINTERV", "PRINTERV",
            "RRINTERV", "EGHEARTRAT"],
    "QS1": ["QSDAY", "SCORE1", "SCORE2", "SCORE3"],
    "QS2": ["QSDAY", "SCORE4", "SCORE5"],
    "PriorMED": ["PTMEDNAM", "PTMEDSTARTDAY", "PTMEDENDDAY", "PTMEDSET", "PTMEDBRESP", "PTMEDREAS"],
    "PriorRAD": ["RADIOSTARTDAY", "RADIOENDDAY", "RADIOSET", "RADIOLOC"],
    "PriorSUR": ["SURGERYDAY", "SURGERYRESIDIS"],
}
LANDMARK = 99
