import json
from pathlib import Path

import numpy as np
import pytest


def test_cusp_roundoff_does_not_create_a_wall_piece(monkeypatch,tmp_path):
    monkeypatch.syspath_prepend(str(Path(__file__).resolve().parents[2]/"verification"/"joukowski"))
    import wall_flux

    layer = dict(stagnation_contour_arc=1.,upper=dict(termination="trailing_edge"),
                 lower=dict(termination="trailing_edge"))
    for name,obj in (("result",dict(status="converged")),("diagnostics",dict(center=[0,0])),
                     ("boundary_layer",layer)):
        (tmp_path/f"{name}.json").write_text(json.dumps(obj))
    monkeypatch.setattr(wall_flux,"wall_pieces",lambda *_:
                        (np.array([0.,1.,2.]),[(0,0,0),(1,1,0)]))
    stations = [dict(branch=side,s=s,edge_speed=1.,displacement_thickness=str(s/10))
                for side in ("upper","lower") for s in (0.,1.)]
    monkeypatch.setattr(wall_flux,"records",lambda *_:stations)
    case = dict(freestream=dict(density=1.))
    stations[-1]["s"] = 1.+1e-14
    pieces,_ = wall_flux.transfer(case,tmp_path)
    assert [p["panel"] for p in pieces]==[0,1]
    np.testing.assert_allclose([p["cv_flux"] for p in pieces],[-.1,-.1])
    stations[-1]["s"] = 1.001
    with pytest.raises(ValueError,match="incompatible trailing-edge"):
        wall_flux.transfer(case,tmp_path)
