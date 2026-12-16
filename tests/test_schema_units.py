"""Schema detection and naming rules; these run without the data download."""

import pytest

from src import ingest


@pytest.mark.parametrize("meta, schema", [
    ({"frame_info": {}, "region_info": {}}, "brass"),
    ({"source_frame_info": {}, "shape_yx": [2, 2]}, "polymer"),
    ({"shape_yx_pixels": [2, 2], "scan_width_um": 1}, "wire"),
    ({"frame": {}, "region": {}}, "supplement"),
    ({"registration_transform": {}}, "derived"),
])
def test_detect_schema(meta, schema):
    assert ingest.detect_schema(meta) == schema


def test_unknown_schema_raises():
    with pytest.raises(ValueError):
        ingest.detect_schema({"something": 1})


@pytest.mark.parametrize("stem, modality, extra", [
    ("bsd_SE", "BSD", {"quadrant": "SE"}),
    ("bsd_se_broad", "BSD", {"quadrant": "SE"}),
    ("sem_se_broad", "SE", {}),
    ("se_60um_4000px", "SE", {}),
    ("r01_sem_se", "SE", {}),
    ("element_map_Z14_Si", "EDS_MAP", {"element": "Si", "atomic_number": 14}),
    ("eds_Cu_60um_1000px", "EDS_MAP", {"element": "Cu"}),
    ("r03_eds_Nb", "EDS_MAP", {"element": "Nb"}),
    ("fire_topography_trace_processed", "AFM_HEIGHT", {"afm_mode": "FIRE", "direction": "trace", "processing": "processed"}),
    ("fire_stiffness_retrace", "FIRE_STIFFNESS", {"direction": "retrace"}),
    ("height_shape_from_shading_processed", "BSD_SFS_HEIGHT", {}),
    ("afm_height_retrace_acquired", "AFM_HEIGHT", {"direction": "retrace", "processing": "acquired"}),
])
def test_classify_name(stem, modality, extra):
    info = ingest.classify_name(stem)
    assert info["modality"] == modality
    for key, value in extra.items():
        assert info[key] == value


def test_units_normalization():
    assert ingest.canonical_units("\u00b5m", "AFM_HEIGHT") == "um"
    assert ingest.canonical_units("nN/\u00b5m", "FIRE_STIFFNESS") == "nN/um"
    assert ingest.canonical_units("% (as reported)", "EDS_MAP") == "relative"
