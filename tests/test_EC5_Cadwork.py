# Encoding in UTF-8 by Anthony PARISOT
"""Tests de la passerelle Cadwork -> MOB (export JSON + MOB.load_cadwork_data)."""

import builtins
import json
import math
import sys
import types
from pathlib import Path

import forallpeople as si
import numpy as np
import pytest

si.environment("structural")
from ourocode.eurocode.core.batiment import Batiment
from ourocode.eurocode.ec5 import cvt as EC5
from ourocode.eurocode.ec5.assemblage import Pointe
from ourocode.eurocode.ec5.cadwork import ourocode_export_mob as cw
from ourocode.eurocode.ec5.element_droit.barre import Barre


def _rot(p, angle):
    c, s = math.cos(math.radians(angle)), math.sin(math.radians(angle))
    return (p[0] * c - p[1] * s, p[0] * s + p[1] * c, p[2])


def box(x0, x1, y0, y1, z0, z1, angle=0):
    pts = [(x, y, z) for x in (x0, x1) for y in (y0, y1) for z in (z0, z1)]
    return [_rot(p, angle) for p in pts]


def model(angle=0):
    """Bâtiment 10 x 8 m, parois de 200 mm d'axe x=0, x=10, y=0, y=8, OSB 12 mm."""
    H, t, e = 2700, 100, 12
    xl = {"x": _rot((1, 0, 0), angle), "y": _rot((0, 1, 0), angle)}
    walls = [
        {"id": 1, "name": "Sud", "storey": "RDC", "xl": xl["x"], "vertices": box(-t, 10000 + t, -t, t, 0, H, angle)},
        {
            "id": 2,
            "name": "Nord",
            "storey": "RDC",
            "xl": xl["x"],
            "vertices": box(-t, 10000 + t, 8000 - t, 8000 + t, 0, H, angle),
        },
        {"id": 3, "name": "Ouest", "storey": "RDC", "xl": xl["y"], "vertices": box(-t, t, -t, 8000 + t, 0, H, angle)},
        {
            "id": 4,
            "name": "Est",
            "storey": "RDC",
            "xl": xl["y"],
            "vertices": box(10000 - t, 10000 + t, -t, 8000 + t, 0, H, angle),
        },
    ]
    openings = [{"id": 50, "name": "Fenêtre", "vertices": box(4000, 5200, -t, t, 900, 2100, angle)}]

    def osb(i, x0, x1, y0, y1, z0=0, z1=H, name="OSB 12"):
        return {
            "id": i,
            "name": name,
            "material": "OSB/3",
            "storey": "RDC",
            "vertices": box(x0, x1, y0, y1, z0, z1, angle),
        }

    panels = []
    # Sud (extérieur y < -100) : 3 x 1250 à gauche de la fenêtre, 4 à droite, 1 au-dessus de la fenêtre
    for k in range(3):
        panels.append(osb(100 + k, 1250 * k, 1250 * (k + 1), -t - e, -t))
    for k, (a, b) in enumerate([(5200, 6450), (6450, 7700), (7700, 8950), (8950, 10000)]):
        panels.append(osb(110 + k, a, b, -t - e, -t))
    panels.append(osb(120, 4000, 5200, -t - e, -t, 2100, H))
    # Isolant : filtré par les mots-clés
    panels.append(
        {"id": 130, "name": "Laine de bois", "material": "Fibre", "vertices": box(0, 1250, -t, -t + 60, 0, H, angle)}
    )
    # Nord : 8 x 1250 face intérieure (y < 7900)
    for k in range(8):
        panels.append(osb(200 + k, 1250 * k, 1250 * (k + 1), 8000 - t - e, 8000 - t))
    # Ouest : extérieur x < -100, 6 x 1250 + 500
    for k in range(6):
        panels.append(osb(300 + k, -t - e, -t, 1250 * k, 1250 * (k + 1)))
    panels.append(osb(306, -t - e, -t, 7500, 8000))
    # Est : panneaux empilés 2 x 1350 de haut, extérieur x > 10100
    for k in range(4):
        panels.append(osb(400 + 2 * k, 10000 + t, 10000 + t + e, 2000 * k, 2000 * (k + 1), 0, 1350))
        panels.append(osb(401 + 2 * k, 10000 + t, 10000 + t + e, 2000 * k, 2000 * (k + 1), 1350, H))
    return walls, panels, openings


@pytest.fixture
def export():
    return cw.build_mob_export(*model())


@pytest.fixture
def mob():
    batiment = Batiment(h_bat=3, d_bat=10.0, b_bat=20.0, alpha_toit=10)
    panel = Barre(b=12, h=1250, section="Rectangulaire", classe="OSB/3 11-18 mm", cs=1, effet_systeme=False)
    montant = Barre(b=45, h=145, section="Rectangulaire", classe="C24", cs=1, effet_systeme=False)
    kw = {
        "d": 2.5,
        "dh": 5,
        "l": 55,
        "qualite": "6.8",
        "n": 1,
        "type_organe": "Pointe circulaire lisse",
        "percage": False,
        "nfile": 1,
        "nCis": 1,
    }
    conn = Pointe(beam_1=panel, beam_2=montant, **kw)
    conn2 = Pointe(beam_1=panel, beam_2=montant, **kw)
    return EC5.MOB._from_parent_class(batiment, connecteurs_int=conn, connecteurs_ext=conn2)


def _by_name(export):
    return {s["name"]: s for s in export["sys_walls"]}


class TestCadworkExport:
    def test_systems_and_geometry(self, export):
        sys_walls = _by_name(export)
        assert set(sys_walls) == {"Sud", "Nord", "Ouest", "Est"}
        sud = sys_walls["Sud"]
        assert sud["etage"] == "RDC" and sud["h_sys_MOB"] == 2.7 and sud["l_sys_MOB"] == 10.2
        # Vue depuis l'extérieur (sud), les abscisses vont vers l'est
        assert sud["alpha_sw"] == 0
        assert sys_walls["Nord"]["alpha_sw"] == 180
        assert sys_walls["Est"]["alpha_sw"] == 90
        assert sud["z_base"] == 0
        assert sys_walls["Ouest"]["alpha_sw"] == 270
        assert sud["Yg"] == 0 and sys_walls["Est"]["Xg"] == 10

    def test_openings_split_walls(self, export):
        sud = _by_name(export)["Sud"]
        assert len(sud["walls"]) == 2
        left, right = sud["walls"]
        assert (left["position"], left["l_MOB"]) == (0.1, 3.75)
        assert (right["position"], right["l_MOB"]) == (5.3, 4.8)
        assert [(p["number"], p["b_panel"]) for p in left["panels"]] == [(3, 1250)]
        assert left["panels"][0]["x_panel"] == 100
        assert left["panels"][0]["z_panel"] == 0
        assert left["panels"][0]["x_positions"] == [100, 1350, 2600]
        assert left["panels"][0]["z_positions"] == [0, 0, 0]
        assert sorted((p["number"], p["b_panel"]) for p in right["panels"]) == [(1, 1050), (3, 1250)]
        assert {p["position_panel"] for w in sud["walls"] for p in w["panels"]} == {"Extérieur"}
        reasons = {i["cadwork_id"]: i["reason"] for i in export["ignored"]}
        assert reasons[120] == "chevauche une ouverture"
        assert 130 not in reasons  # filtré par mot-clé, jamais candidat

    def test_sides_and_stack(self, export):
        sys_walls = _by_name(export)
        nord = sys_walls["Nord"]["walls"][0]["panels"]
        assert nord[0]["position_panel"] == "Intérieur" and nord[0]["number"] == 8
        est = sys_walls["Est"]["walls"][0]["panels"]
        assert len(est) == 8
        tops = [p for p in est if p["on_top_of"]]
        assert len(tops) == 4
        keys = {p["key"]: p for p in est}
        assert all(keys[p["on_top_of"]]["on_top_of"] is None for p in tops)
        assert all(p["h_panel"] == 1350 for p in est)

    def test_rotation_invariant(self, export):
        rotated = cw.build_mob_export(*model(angle=30))
        for a, b in zip(export["sys_walls"], rotated["sys_walls"]):
            assert a["l_sys_MOB"] == b["l_sys_MOB"]
            assert [w["l_MOB"] for w in a["walls"]] == [w["l_MOB"] for w in b["walls"]]
            assert math.isclose((a["alpha_sw"] + 30) % 360, b["alpha_sw"], abs_tol=0.01)
            xg, yg, _ = _rot((a["Xg"], a["Yg"], 0), 30)
            assert math.isclose(xg, b["Xg"], abs_tol=2e-3) and math.isclose(yg, b["Yg"], abs_tol=2e-3)

    def test_no_keyword_filter_rejects_thick_panel(self):
        data = cw.build_mob_export(*model(), options={"panel_keywords": []})
        reasons = {i["cadwork_id"]: i["reason"] for i in data["ignored"]}
        assert reasons[130].startswith("non parallèle")

    def test_wall_thickness_openings_and_non_structural_panel_exported(self, export):
        sud = _by_name(export)["Sud"]
        assert export["version"] == 5
        assert sud["wall_thickness"] == pytest.approx(0.2)
        assert sud["openings"] == [{"position": 4.1, "length": 1.2, "z_position": 0.9, "height": 1.2}]
        assert [p["cadwork_ids"] for p in sud["non_structural_panels"]] == [[120]]
        assert sud["non_structural_panels"][0]["key"] == "cw120_vis"
        assert export["visual_systems"] == []

    def test_panel_crossing_opening_is_clipped_into_full_height_segments(self):
        walls = [
            {"id": 1, "name": "Facade", "storey": "RDC", "xl": (1, 0, 0),
             "vertices": box(0, 10000, -100, 100, 0, 2700)},
            {"id": 2, "name": "Refend", "storey": "RDC", "xl": (0, 1, 0),
             "vertices": box(4900, 5100, 100, 4000, 0, 2700)},
        ]
        openings = [{"id": 50, "name": "Fenêtre", "vertices": box(4000, 5200, -100, 100, 900, 2100)}]
        panels = [{"id": 10, "name": "OSB", "vertices": box(3500, 6000, -112, -100, 0, 2700)}]
        export = cw.build_mob_export(walls, panels, openings)
        facade = _by_name(export)["Facade"]
        assert not export["ignored"]
        assert len(facade["walls"]) == 2
        left, right = facade["walls"]
        assert (left["position"], left["l_MOB"]) == (3.5, 0.5)
        assert (right["position"], right["l_MOB"]) == (5.2, 0.8)
        keys = [p["key"] for wall in facade["walls"] for p in wall["panels"]]
        assert keys == ["cw10_1", "cw10_2"]

    def test_largeur_residuelle_au_bord_ouverture_testee_h_sur_b(self, mob, tmp_path):
        walls = [
            {"id": 1, "name": "Facade", "storey": "RDC", "xl": (1, 0, 0),
             "vertices": box(0, 10000, -100, 100, 0, 2700)},
            {"id": 2, "name": "Refend", "storey": "RDC", "xl": (0, 1, 0),
             "vertices": box(4900, 5100, 100, 4000, 0, 2700)},
        ]
        openings = [{"id": 50, "name": "Fenêtre", "vertices": box(4000, 5200, -100, 100, 900, 2100)}]
        panels = [{"id": 10, "name": "OSB", "vertices": box(3500, 6000, -112, -100, 0, 2700)}]
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(cw.build_mob_export(walls, panels, openings)), encoding="utf-8")
        mob.load_cadwork_data(str(path))
        panels = mob.data_panels
        # 2700 / 500 = 5,4 > 4 : largeur résiduelle non contreventante ; 2700 / 800 = 3,4 : contreventante.
        assert panels["S1_W1_P1"]["Largeur"] == 500 * si.mm and panels["S1_W1_P1"]["Contreventement"] is False
        assert panels["S1_W2_P1"]["Largeur"] == 800 * si.mm and panels["S1_W2_P1"]["Contreventement"] is True

    def test_partial_height_panel_crossing_opening_stays_non_structural(self):
        walls = [{"id": 1, "name": "Facade", "storey": "RDC", "xl": (1, 0, 0),
                  "vertices": box(0, 10000, -100, 100, 0, 2700)}]
        openings = [{"id": 50, "name": "Fenêtre", "vertices": box(4000, 5200, -100, 100, 900, 2100)}]
        panels = [{"id": 10, "name": "OSB", "vertices": box(3500, 6000, -112, -100, 2100, 2700)}]
        export = cw.build_mob_export(walls, panels, openings)
        assert export["sys_walls"] == []
        visual = export["visual_systems"][0]
        assert visual["walls"] == []
        assert [p["cadwork_ids"] for p in visual["non_structural_panels"]] == [[10]]
        reasons = {i["cadwork_id"]: i["reason"] for i in export["ignored"]}
        assert reasons[10] == "hors pleine hauteur de mur"

    def test_stacked_panels_crossing_opening_are_clipped_as_structural_columns(self):
        walls = [{"id": 1, "name": "Facade", "storey": "RDC", "xl": (1, 0, 0),
                  "vertices": box(0, 10000, -100, 100, 0, 2700)}]
        openings = [{"id": 50, "name": "Fenêtre", "vertices": box(4000, 5200, -100, 100, 900, 2100)}]
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(3500, 6000, -112, -100, 0, 1350)},
            {"id": 11, "name": "OSB", "vertices": box(3500, 6000, -112, -100, 1350, 2700)},
        ]
        export = cw.build_mob_export(walls, panels, openings)
        facade = _by_name(export)["Facade"]
        assert len(facade["walls"]) == 2
        assert not facade["non_structural_panels"]
        keys = [p["key"] for wall in facade["walls"] for p in wall["panels"]]
        assert len(keys) == 4
        assert len(set(keys)) == 4
        assert sum(1 for p in facade["walls"][0]["panels"] if p["on_top_of"]) == 1

    def test_panels_continuous_across_floor_margins_are_structural(self):
        walls = [{"id": 1, "name": "Facade", "storey": "R+1", "xl": (1, 0, 0),
                  "vertices": box(0, 5800, -100, 100, 3010, 5920)}]
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(0, 1196, -112, -100, 2970, 5770)},
            {"id": 11, "name": "OSB", "vertices": box(0, 1196, -112, -100, 5774, 5845)},
        ]
        export = cw.build_mob_export(walls, panels)
        facade = _by_name(export)["Facade"]
        assert export["visual_systems"] == []
        assert len(facade["walls"]) == 1
        out = facade["walls"][0]["panels"]
        assert [p["cadwork_ids"] for p in out] == [[10], [11]]
        assert out[1]["on_top_of"] == out[0]["key"]
        assert not facade["non_structural_panels"]

    def test_full_height_chain_is_not_rejected_with_separate_lintel(self):
        walls = [{"id": 1, "name": "Facade", "storey": "RDC", "xl": (1, 0, 0),
                  "vertices": box(0, 3000, -100, 100, 0, 2700)}]
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(0, 1200, -112, -100, -20, 2580)},
            {"id": 11, "name": "OSB", "vertices": box(0, 1200, -112, -100, 2650, 2700)},
        ]
        export = cw.build_mob_export(walls, panels)
        facade = _by_name(export)["Facade"]
        out = facade["walls"][0]["panels"]
        assert [p["cadwork_ids"] for p in out] == [[10]]
        assert [p["cadwork_ids"] for p in facade["non_structural_panels"]] == [[11]]

    def test_unbraced_wall_is_kept_for_visualisation_only(self):
        walls = [{"id": 1, "name": "Facade", "storey": "RDC", "xl": (1, 0, 0),
                  "vertices": box(0, 10000, -100, 100, 0, 2700)}]
        export = cw.build_mob_export(walls, [])
        assert export["sys_walls"] == []
        assert len(export["visual_systems"]) == 1
        visual = export["visual_systems"][0]
        assert visual["walls"] == []
        assert visual["wall_thickness"] == pytest.approx(0.2)
        assert visual["l_sys_MOB"] == pytest.approx(10.0)


class TestLoadCadworkData:
    def test_regenerates_mob(self, export, mob, tmp_path):
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        mapping = mob.load_cadwork_data(str(path), couturage_ext_rive=100, couturage_ext_inter=200)
        assert mapping == {"S1": "Sud", "S2": "Nord", "S3": "Ouest", "S4": "Est"}
        walls = mob.data_walls
        assert list(walls) == ["S1_W1", "S1_W2", "S2_W1", "S3_W1", "S4_W1"]
        assert walls["S1_W1"]["Couturage ext. rive"] == 100 * si.mm
        assert "Couturage int. rive" not in walls["S1_W1"]
        assert "Couturage ext. rive" not in walls["S2_W1"] and walls["S2_W1"]["Couturage int. rive"] == 150 * si.mm
        panels = mob.data_panels
        assert panels["S1_W1_P1"]["Nombre"] == 3 and panels["S1_W1_P1"]["Largeur"] == 1250 * si.mm
        assert len(mob._list_on_top_of) == 4
        assert panels["S4_W1_P2"]["On top of"] == "S4_W1_P1"

        Ks = mob.get_Kser_wall()
        assert all(Ks["Kser système de mur"].apply(lambda k: k.value) > 0)
        res = mob.calculate_loads_and_deformations(Fw_Ed_ELS=10, Fw_Ed_ELU=15, XFw=5, YFw=4, etage="RDC")
        F = sum(
            res.loc[s, "Fv,Ed,i ELU"].value * math.cos(math.radians(mob.data["RDC"][s]["alpha_sw"])) for s in res.index
        )
        assert np.isclose(abs(F), 15e3)

        save = tmp_path / "mob.json"
        mob.save_walls_data(str(save))
        reloaded = EC5.MOB._from_parent_class(mob)
        reloaded.load_walls_data(str(save))
        assert list(reloaded.data_panels) == list(panels)

    def test_charge_lineique_globale_et_par_paroi(self, export, mob, tmp_path, caplog):
        export["sys_walls"][1]["g_k_lin"] = 3.0
        export["sys_walls"][2]["h_sys_MOB"] = export["sys_walls"][2]["h_etage"] + 0.2
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        with caplog.at_level("WARNING"):
            mob.load_cadwork_data(str(path), g_k_lin=5.0)
        assert mob.data_walls["S1_W1"]["Charge linéique G"] == 5 * si.kN / si.m
        assert mob.data_walls["S2_W1"]["Charge linéique G"] == 3 * si.kN / si.m
        assert "supérieure à l'étage" in caplog.text

    def test_charge_g_par_etage(self, export, mob, tmp_path):
        export["sys_walls"][1]["g_k_lin"] = 3.0
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        mob.load_cadwork_data(str(path), g_k_lin=5.0, g_k_lin_etages={"RDC": 4.0})
        assert mob.data_walls["S1_W1"]["Charge linéique G"] == 4 * si.kN / si.m
        assert mob.data_walls["S2_W1"]["Charge linéique G"] == 3 * si.kN / si.m

    def test_origine_de_paroi_exportee(self, export, mob, tmp_path):
        sud = _by_name(export)["Sud"]
        assert (sud["x_origin"], sud["y_origin"]) == (pytest.approx(-0.1), pytest.approx(0.0))
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        mob.load_cadwork_data(str(path))
        mob.get_Kser_wall()
        geo = mob._sys_wall_geometry("S1", mob.data["RDC"]["S1"])
        (x0, y0), (x1, _y1) = geo["walls"]["S1_W1"]
        assert (x0, y0, x1) == (pytest.approx(0.0), pytest.approx(0.0), pytest.approx(3.75))
        (x0, _), _ = geo["walls"]["S1_W2"]
        assert x0 == pytest.approx(5.2)

    def test_faces_identiques_panneau_double_complet(self, mob):
        s = mob.add_sys_wall(h_etage=2.7, h_sys_MOB=2.7, l_sys_MOB=3.0, etage="RDC")
        w = mob.add_wall_to_sys(s, position=0, l_MOB=1.25, couturage_int_rive=150, couturage_int_inter=300)
        p = mob.add_panel_to_wall(w, h_panel=2700, b_panel=1250, position_panel="Extérieur")
        assert mob.data_panels[p]["Panneau double"] == "Panneau et organe identiques"

    @staticmethod
    def _gable_export():
        def prism(profile, y0, y1):
            return [(x, y, z) for x, z in profile for y in (y0, y1)]

        gable = [(0, 0), (6000, 0), (6000, 2500), (3000, 4500), (0, 2500)]
        walls = [
            {"id": 1, "name": "Pignon", "storey": "R+1", "xl": (1, 0, 0), "vertices": prism(gable, -100, 100)},
            {"id": 2, "name": "Refend", "storey": "R+1", "xl": (0, 1, 0),
             "vertices": box(2900, 3100, 100, 5000, 0, 2500)},
        ]
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(0, 1200, -112, -100, 0, 2500)},
            {"id": 11, "name": "OSB", "vertices": box(1200, 2400, -112, -100, 0, 3700)},
            {"id": 12, "name": "OSB", "vertices": box(2900, 3100, 112, 100, 0, 2500)},
            # Jusqu'à l'égout seulement : contreventant en diaphragme d'étage, pas en rampant.
            {"id": 13, "name": "OSB", "vertices": box(3600, 4800, -112, -100, 0, 2500)},
            # Entièrement au-dessus de l'égout et dépassant les panneaux bas.
            {"id": 14, "name": "OSB", "vertices": box(4800, 5400, -112, -100, 2500, 4500)},
        ]
        return cw.build_mob_export(walls, panels)

    def test_pignon_exporte_profil_et_panneaux_hauteur_locale(self):
        pignon = _by_name(self._gable_export())["Pignon"]
        assert pignon["gable"] and (pignon["h_left"], pignon["h_right"]) == (2.5, 2.5)
        assert pignon["top_profile"] == [[0.0, 2.5], [3.0, 4.5], [6.0, 2.5]]
        # Panneau de 3,7 m au droit du rampant : continu sur la hauteur locale, donc structural.
        panels = {p["key"]: p for w in pignon["walls"] for p in w["panels"]}
        assert sorted(p["b_panel"] for p in panels.values()) == [200.0, 600.0, 1200.0, 1200.0, 1200.0]
        assert {k: p["covers_rampant"] for k, p in panels.items()} == {
            "cw10": True, "cw11": True, "cw12": False, "cw13": False, "cw14": False}

    @pytest.mark.parametrize("mode, h_sys, h_second", [
        ("Diaphragme à l'étage", 2.5, 2500), ("Rampant contreventant", 4.5, 3700)])
    def test_pignon_modes(self, mob, tmp_path, mode, h_sys, h_second):
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(self._gable_export()), encoding="utf-8")
        mob.load_cadwork_data(str(path), pignon=mode)
        sys_wall = mob.data["R+1"]["S1"]
        assert sys_wall["Pignon"] == mode
        assert sys_wall["Hauteur du système de mur"] == h_sys * si.m
        second = mob.data_panels["S1_W1_P2"]
        assert second["Hauteur"] == h_second * si.mm and second["Contreventement"] is True
        assert ("Hauteur de référence" in second) is (mode == "Rampant contreventant")
        # Panneau au-dessus de l'égout écarté : la longueur du mur (bras de levier) n'en tient pas compte.
        rampant = mode == "Rampant contreventant"
        wall = mob.data_walls["S1_W1"]
        assert wall["Longueur"] == (2.4 if rampant else 4.8) * si.m
        mob.get_Kser_wall()

    def test_pignon_triangulaire_sans_egout_non_contreventant(self, mob, tmp_path):
        def prism(profile, y0, y1):
            return [(x, y, z) for x, z in profile for y in (y0, y1)]

        walls = [
            {"id": 1, "name": "Triangle", "storey": "R+1", "xl": (1, 0, 0),
             "vertices": prism([(0, 0), (6000, 0), (3000, 2000)], -100, 100)},
            {"id": 2, "name": "Refend", "storey": "R+1", "xl": (0, 1, 0),
             "vertices": box(2900, 3100, 100, 5000, 0, 2500)},
        ]
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(2000, 4000, -112, -100, 0, 1800)},
            {"id": 12, "name": "OSB", "vertices": box(3100, 3112, 100, 3100, 0, 2500)},
        ]
        export = cw.build_mob_export(walls, panels)
        tri = _by_name(export)["Triangle"]
        assert tri["gable"] and (tri["h_left"], tri["h_right"]) == (0.0, 0.0)
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        mob.load_cadwork_data(str(path))
        assert len(mob.data["R+1"]) == 1

    def test_taux_nul_pour_systeme_sans_raideur(self):
        assert EC5.MOB._ratio_percent(float("nan") * si.kN, 0 * si.kN) == float("inf")
        assert EC5.MOB._ratio_percent(0 * si.kN, 0 * si.kN) == 0.0
        assert EC5.MOB._ratio_percent(1 * si.kN, 0 * si.kN) == float("inf")

    def test_matches_manual_definition(self, export, mob, tmp_path):
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        mob.load_cadwork_data(str(path))
        k_import = mob.get_Kser_wall().loc["S1", "Kser système de mur"].value

        manual = EC5.MOB._from_parent_class(
            mob, connecteurs_int=mob._connecteurs["Intérieur"], connecteurs_ext=mob._connecteurs["Extérieur"]
        )
        s = manual.add_sys_wall(h_etage=2.7, h_sys_MOB=2.7, l_sys_MOB=10.2, etage="RDC")
        w1 = manual.add_wall_to_sys(s, position=0.1, l_MOB=3.75, couturage_int_rive=0, couturage_int_inter=0)
        manual.add_panel_to_wall(w1, h_panel=2700, b_panel=1250, number=3, position_panel="Extérieur")
        w2 = manual.add_wall_to_sys(s, position=5.3, l_MOB=4.8, couturage_int_rive=0, couturage_int_inter=0)
        manual.add_panel_to_wall(w2, h_panel=2700, b_panel=1250, number=3, position_panel="Extérieur")
        manual.add_panel_to_wall(w2, h_panel=2700, b_panel=1050, number=1, position_panel="Extérieur")
        k_manual = manual.get_Kser_wall().loc["S1", "Kser système de mur"].value
        assert np.isclose(k_import, k_manual)

    def test_stacked_panels_kser_in_series(self, export, mob, tmp_path):
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        mob.load_cadwork_data(str(path))
        mob.get_Kser_wall()
        k_wall = mob.data_Kser_walls.loc["S4_W1", "Kser mur"].value
        kp = mob.data_Kser_panels["Kser,p unit."].apply(lambda k: k.value)
        panels = {n: p for n, p in mob.data_panels.items() if n.startswith("S4_W1_")}
        tops = {n: p["On top of"] for n, p in panels.items() if p.get("On top of")}
        assert tops
        expected = sum(panels[b]["Nombre"] * kp[t] * kp[b] / (kp[t] + kp[b]) for t, b in tops.items())
        expected += sum(p["Nombre"] * kp[n] for n, p in panels.items() if n not in tops and n not in tops.values())
        assert np.isclose(k_wall, expected)

    def test_narrow_non_contreventing_wall_does_not_crash(self, export, mob, tmp_path):
        data = json.loads(json.dumps(export))
        data["sys_walls"].append(
            {
                "cadwork_id": 999,
                "name": "Trumeau étroit",
                "etage": "RDC",
                "h_etage": 2.8,
                "h_sys_MOB": 2.8,
                "l_sys_MOB": 0.195,
                "Xg": 5.0,
                "Yg": 4.0,
                "alpha_sw": 0.0,
                "walls": [
                    {
                        "position": 0.0,
                        "l_MOB": 0.195,
                        "panels": [
                            {
                                "key": "cw999",
                                "cadwork_ids": [999],
                                "position_panel": "Intérieur",
                                "h_panel": 2800.0,
                                "b_panel": 195.0,
                                "number": 1,
                                "thickness": 12.0,
                                "material": "OSB 3",
                                "on_top_of": None,
                            }
                        ],
                    }
                ],
            }
        )
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        mob.load_cadwork_data(str(path))
        mob.calculate_loads_and_deformations(Fw_Ed_ELS=10, Fw_Ed_ELU=15, XFw=5, YFw=4, etage="RDC")

        assert mob._val(mob.data_walls_loads.loc["S5_W1", "Fv,Ed,i ELU"]) == 0
        mob.taux_walls()
        assert mob.taux_FvRd_walls.loc["S5_W1", "Taux cisaillement (%)"] == 0.0
        assert mob.taux_FvRd_sys_walls.loc["S5", "Taux cisaillement (%)"] == 0.0
        assert math.isinf(mob.taux_FvRd_sys_walls.loc["S5", "Taux déplacement (%)"])

    def test_unique_bim_storey_resolves_default_rdc(self, export, mob, tmp_path):
        data = json.loads(json.dumps(export))
        for sys_wall in data["sys_walls"]:
            sys_wall["etage"] = "Bâtiment A niveau R+1"
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(data), encoding="utf-8")
        mob.load_cadwork_data(str(path))

        result = mob.calculate_loads_and_deformations(Fw_Ed_ELS=10, Fw_Ed_ELU=15, XFw=5, YFw=4, etage="RDC")
        assert result.loc["S1", "Étage"] == "Bâtiment A niveau R+1"
        mob.add_sys_wall(h_etage=2.8, h_sys_MOB=2.8, l_sys_MOB=4.0, etage="Niveau haut R+2 aile gauche")
        assert mob._resolve_etage("R+2") == "Niveau haut R+2 aile gauche"

    def test_load_and_save_with_path_do_not_require_pyside(self, export, mob, tmp_path, monkeypatch):
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        real_import = builtins.__import__

        def blocked_import(name, *args, **kwargs):
            if name.startswith("PySide6"):
                raise ModuleNotFoundError(name)
            return real_import(name, *args, **kwargs)

        monkeypatch.setattr(builtins, "__import__", blocked_import)
        mob.load_cadwork_data(str(path))
        save = tmp_path / "mob.json"
        mob.save_walls_data(str(save))
        assert save.exists()

    def test_missing_connector(self, export, tmp_path):
        batiment = Batiment(h_bat=3, d_bat=10.0, b_bat=20.0, alpha_toit=10)
        panel = Barre(b=12, h=1250, section="Rectangulaire", classe="OSB/3 11-18 mm", cs=1, effet_systeme=False)
        montant = Barre(b=45, h=145, section="Rectangulaire", classe="C24", cs=1, effet_systeme=False)
        conn = Pointe(
            d=2.5,
            dh=5,
            l=55,
            qualite="6.8",
            n=1,
            type_organe="Pointe circulaire lisse",
            percage=False,
            beam_1=panel,
            beam_2=montant,
            nfile=1,
            nCis=1,
        )
        mob = EC5.MOB._from_parent_class(batiment, connecteurs_ext=conn)
        path = tmp_path / "cadwork.json"
        path.write_text(json.dumps(export), encoding="utf-8")
        with pytest.raises(ValueError, match="Intérieur"):
            mob.load_cadwork_data(str(path))
        assert mob.data == {}

    def test_wrong_format(self, mob, tmp_path):
        path = tmp_path / "other.json"
        path.write_text(json.dumps({"RDC": {}}), encoding="utf-8")
        with pytest.raises(ValueError, match="Cadwork"):
            mob.load_cadwork_data(str(path))


class TestCadworkApi:
    """Simule les contrôleurs Cadwork pour vérifier la lecture du modèle et l'écriture du JSON."""

    @pytest.fixture
    def fake_cadwork(self, monkeypatch):
        walls, panels, openings = model()
        elements = {e["id"]: ("wall", e) for e in walls}
        elements.update({e["id"]: ("panel", e) for e in panels})
        elements.update({e["id"]: ("opening", e) for e in openings})
        messages = []
        mods = {
            "cadwork": {},
            "element_controller": {
                "get_active_identifiable_element_ids": list,
                "get_visible_identifiable_element_ids": lambda: list(elements),
            },
            "attribute_controller": {
                "get_name": lambda i: elements[i][1]["name"],
                "is_framed_wall": lambda i: elements[i][0] == "wall",
                "is_opening": lambda i: elements[i][0] == "opening",
                "is_panel": lambda i: elements[i][0] == "panel",
                "get_element_material_name": lambda i: elements[i][1].get("material", ""),
                "get_group": lambda i: "",
                "get_subgroup": lambda i: "",
                "get_comment": lambda i: "",
            },
            "geometry_controller": {
                "get_element_vertices": lambda i: elements[i][1]["vertices"],
                "get_xl": lambda i: elements[i][1]["xl"],
            },
            "bim_controller": {
                "get_storey": lambda i: "RDC",
                "get_building": lambda i: "B",
                "get_all_buildings": lambda: ["B"],
                "get_all_storeys": lambda b: ["RDC", "R+1"],
                "get_storey_height": lambda b, s: {"RDC": 0.0, "R+1": 2950.0}[s],
            },
            "utility_controller": {
                "get_3d_file_path": lambda: "C:/projet.3d",
                "get_new_user_file_from_dialog": lambda f: "",
                "print_message": lambda msg, r, c: messages.append(msg),
            },
        }
        for name, funcs in mods.items():
            monkeypatch.setitem(sys.modules, name, types.SimpleNamespace(**funcs))
        return messages

    def test_export_from_cadwork(self, fake_cadwork, tmp_path):
        path = cw.export_from_cadwork(str(tmp_path / "export"))
        assert path.endswith("export.json")
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        assert data["format"] == cw.FORMAT and data["source"] == "C:/projet.3d"
        assert len(data["sys_walls"]) == 4 and data["sys_walls"][0]["h_etage"] == 2.95
        assert "4 parois, 5 murs" in fake_cadwork[0]

    def test_elements_hors_mob_ignores(self, fake_cadwork, tmp_path, monkeypatch):
        """Les éléments hors MOB ne sont pas interrogés (leur géométrie peut être illisible)."""
        reference = json.loads(Path(cw.export_from_cadwork(str(tmp_path / "ref.json"))).read_text(encoding="utf-8"))
        gc, ac, ec = (sys.modules[n] for n in ("geometry_controller", "attribute_controller", "element_controller"))
        ids = ec.get_visible_identifiable_element_ids()

        def vertices(i, f=gc.get_element_vertices):
            if i == 999:
                raise TypeError("Unable to convert function return value to a Python type!")
            return f(i)

        monkeypatch.setattr(ec, "get_visible_identifiable_element_ids", lambda: [*ids, 999])
        originals = {n: getattr(ac, n) for n in ("is_framed_wall", "is_opening", "is_panel")}
        for name, func in originals.items():
            monkeypatch.setattr(ac, name, lambda i, f=func: i != 999 and f(i))
        monkeypatch.setattr(gc, "get_element_vertices", vertices)
        data = json.loads(Path(cw.export_from_cadwork(str(tmp_path / "out.json"))).read_text(encoding="utf-8"))
        assert data["sys_walls"] == reference["sys_walls"]

    def test_dialog_cancelled(self, fake_cadwork):
        assert cw.export_from_cadwork() == ""


class TestCadworkEdgeCases:
    H = 2700

    def _facade_and_refend(self):
        walls = [
            {
                "id": 1,
                "name": "Facade",
                "storey": "RDC",
                "xl": (1, 0, 0),
                "vertices": box(0, 10000, -100, 100, 0, self.H),
            },
            {
                "id": 2,
                "name": "Refend",
                "storey": "RDC",
                "xl": (0, 1, 0),
                "vertices": box(4900, 5100, 100, 4000, 0, self.H),
            },
        ]
        return walls

    def test_t_junction_panel_kept_on_facade(self):
        walls = self._facade_and_refend()
        # Panneau intérieur de façade centré au droit du refend : centre aussi contenu dans le refend
        panels = [{"id": 10, "name": "OSB", "vertices": box(4400, 5600, 100, 112, 0, self.H)}]
        export = cw.build_mob_export(walls, panels)
        facade = _by_name(export)["Facade"]
        assert not export["ignored"]
        assert facade["walls"][0]["panels"][0]["b_panel"] == 1200

    def test_overlapping_layers_not_stacked(self):
        walls = self._facade_and_refend()[:1]
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(0, 1250, -112, -100, 0, self.H)},
            {"id": 11, "name": "OSB", "vertices": box(0, 1250, -124, -112, 0, self.H)},
        ]
        export = cw.build_mob_export(walls, panels)
        out = export["sys_walls"][0]["walls"][0]["panels"]
        assert all(p["on_top_of"] is None for p in out)

    def test_storey_heights_per_building(self):
        levels = {"A": {"RDC": 0.0, "R+1": 3000.0}, "B": {"RDC": 500.0, "R+1": 3300.0}}
        bc = types.SimpleNamespace(
            get_all_buildings=lambda: list(levels),
            get_all_storeys=lambda b: list(levels[b]),
            get_storey_height=lambda b, s: levels[b][s],
        )
        heights = cw._storey_heights(bc, {"A / RDC", "B / RDC"}, multi=True)
        assert heights == {"A / RDC": 3.0, "B / RDC": 2.8}

    def test_layers_of_different_thickness_not_grouped(self):
        walls = self._facade_and_refend()[:1]
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(0, 1250, -112, -100, 0, self.H)},
            {"id": 11, "name": "OSB", "vertices": box(0, 1250, -127, -112, 0, self.H)},
        ]
        out = cw.build_mob_export(walls, panels)["sys_walls"][0]["walls"][0]["panels"]
        assert sorted(p["thickness"] for p in out) == [12, 15]

    def test_unassigned_storey_keeps_elevation_fallback(self):
        assert cw._storey_label("B", "", True) == ""
        assert cw._storey_label("B", "RDC", True) == "B / RDC"

    @pytest.mark.parametrize(("default", "expected"), [(None, "Niveau 0.00 m"), ("RDC", "RDC")])
    def test_unassigned_storeys_split_by_building(self, default, expected):
        walls = self._facade_and_refend()
        for w, building in zip(walls, "AB", strict=True):
            w.update(storey="", building=building)
        panels = [
            {"id": 10, "name": "OSB", "vertices": box(0, 1250, -112, -100, 0, self.H)},
            {"id": 11, "name": "OSB", "vertices": box(4888, 4900, 200, 1450, 0, self.H)},
        ]
        export = cw.build_mob_export(walls, panels, options={"default_storey": default})
        assert {s["etage"] for s in export["sys_walls"]} == {f"A / {expected}", f"B / {expected}"}
