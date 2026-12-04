# Encoding in UTF-8 by Anthony PARISOT
"""Export des murs ossature bois (MOB) de Cadwork 3D vers ourocode.

Ce module est **autonome** (bibliothèque standard uniquement) : il s'exécute dans
l'interpréteur Python de Cadwork 3D, sans ourocode installé. Il produit un fichier JSON
relu côté ourocode par ``MOB.load_cadwork_data``, qui régénère les appels
``add_sys_wall`` / ``add_wall_to_sys`` / ``add_panel_to_wall``.

Installation dans Cadwork (plugin API) :
    copier ce fichier dans ``<userprofil>/3d/API.x64/ourocode_export_mob/ourocode_export_mob.py``
    puis lancer le plugin « ourocode_export_mob » depuis la barre des plugins.

Règles de conversion (voir ``build_mob_export``) :
    - chaque « paroi ossature » (``attribute_controller.is_framed_wall``) devient un système de mur ;
    - les ouvertures (``is_opening``) situées dans la paroi la découpent en murs (trumeaux) ;
    - les panneaux (``is_panel``) situés dans la paroi, parallèles à son plan, filtrés par mots-clés,
      deviennent des panneaux de contreventement ; ceux qui traversent une ouverture sont découpés
      horizontalement pour conserver leurs portions situées dans les trumeaux pleins ;
    - la face extérieure est celle opposée au centre de gravité en plan des parois de l'étage ;
    - deux panneaux superposés dans un même trumeau sont liés par ``on_top_of`` ;
    - depuis la version 2, chaque panneau exporte aussi ``x_panel``/``z_panel`` et les positions
      individuelles ``x_positions``/``z_positions`` (mm, repère local de la paroi) ;
    - depuis la version 3, chaque paroi exporte ``wall_thickness`` (m), ses ouvertures réelles et
      les panneaux hors trumeau plein dans ``non_structural_panels`` pour la visualisation ;
    - depuis la version 5, les parois pignon (triangle, trapèze) exportent ``gable``, ``h_left``/``h_right``
      et ``top_profile`` (m, repère de la paroi) ; la continuité verticale des panneaux est jugée sur la
      hauteur locale de la paroi au droit du panneau ;
    - depuis la version 4, chaque paroi exporte son extrémité gauche ``x_origin``/``y_origin`` (m, plan,
      mi-épaisseur), origine des positions de murs et de panneaux ;
    - une colonne de panneaux est structurale lorsqu'elle est verticalement continue sur au moins
      ``min_vertical_coverage`` de la hauteur de la paroi, ce qui accepte les retraits de rive et
      les continuités de plancher sans compter les linteaux isolés.

Le contenu de la sélection active est exporté ; à défaut, tous les éléments visibles.
"""

from __future__ import annotations

import itertools
import json
import math

FORMAT = "ourocode.MOB.cadwork"
VERSION = 5

# Options par défaut, modifiables en tête de script ou via build_mob_export(options=...)
DEFAULT_OPTIONS = {
    # Mots-clés (insensibles à la casse) recherchés dans le nom, le matériau, le groupe, le sous-groupe
    # et le commentaire des panneaux. Liste vide = tous les panneaux de la paroi sont retenus.
    "panel_keywords": ["OSB", "contrevent", "CTB", "contreplaqu"],
    # Épaisseur maximale (mm) d'un panneau de contreventement (élimine isolants, panneaux à plat...).
    "max_panel_thickness": 40.0,
    # Tolérance géométrique (mm) d'appartenance d'un élément à une paroi.
    "tolerance": 20.0,
    # Longueur minimale (mm) d'un trumeau conservé.
    "min_wall_length": 100.0,
    # Hauteur minimale (mm) d'une paroi contreventante : les parois plus basses (rives, allèges,
    # bandeaux modélisés en paroi ossature) sont exportées pour la visualisation seulement.
    "min_wall_height": 1000.0,
    # Fraction minimale de la hauteur de paroi couverte sans rupture verticale pour qu'une
    # colonne de panneaux soit considérée contreventante (0,8 = 80 %).
    "min_vertical_coverage": 0.8,
    # Nom de l'étage si l'élément n'est rattaché à aucun étage BIM.
    "default_storey": None,
}


# ----------------------------------------------------------------------
# Géométrie (pure Python, testable hors Cadwork)
# ----------------------------------------------------------------------


def _dot2(a, b):
    return a[0] * b[0] + a[1] * b[1]


def _extent(vertices, origin, u, n):
    """Étendues (min, max) d'un nuage de points selon u, n (plan) et z."""
    s = [_dot2((v[0] - origin[0], v[1] - origin[1]), u) for v in vertices]
    t = [_dot2((v[0] - origin[0], v[1] - origin[1]), n) for v in vertices]
    z = [v[2] for v in vertices]
    return (min(s), max(s)), (min(t), max(t)), (min(z), max(z))


def _horizontal_axis(xl, vertices):
    """Direction horizontale unitaire de la paroi (XL projeté, sinon plus grande étendue en plan)."""
    if xl is not None:
        norm = math.hypot(xl[0], xl[1])
        if norm > 1e-6:
            return (xl[0] / norm, xl[1] / norm)
    best, best_len = (1.0, 0.0), 0.0
    for i, a in enumerate(vertices):
        for b in vertices[i + 1 :]:
            d = math.hypot(b[0] - a[0], b[1] - a[1])
            if d > best_len:
                best, best_len = ((b[0] - a[0]) / d, (b[1] - a[1]) / d), d
    return best


def _text_of(element):
    keys = ("name", "material", "group", "subgroup", "comment")
    return " ".join(str(element.get(k) or "") for k in keys).lower()


def _subtract_intervals(base, holes):
    """Retire les intervalles holes de l'intervalle base. Retourne la liste des intervalles restants."""
    segments = [base]
    for h0, h1 in sorted(holes):
        new = []
        for a, b in segments:
            if h1 <= a or h0 >= b:
                new.append((a, b))
                continue
            if h0 > a:
                new.append((a, h0))
            if h1 < b:
                new.append((h1, b))
        segments = new
    return segments


def _wall_frame(wall):
    """Repère de la paroi : origine, axe u, normale n, étendues et épaisseur (mm)."""
    verts = wall["vertices"]
    a = _horizontal_axis(wall.get("xl"), verts)
    n = (-a[1], a[0])
    p0 = (verts[0][0], verts[0][1])
    (s0, s1), (t0, t1), (z0, z1) = _extent(verts, p0, a, n)
    return {"p0": p0, "u": a, "n": n, "s": (s0, s1), "t": (t0, t1), "z": (z0, z1), "vertices": verts}


def _round(x, nd=3):
    return round(float(x), nd)


def build_mob_export(
    walls: list, panels: list, openings: list = (), options: dict | None = None, storeys: dict | None = None
) -> dict:
    """Construit le dictionnaire d'export MOB à partir de la géométrie brute Cadwork.

    Args:
        walls (list): Parois ossature : dicts ``{"id", "name", "storey", "vertices", "xl"}``,
            ``vertices`` = liste de points (x, y, z) globaux en mm, ``xl`` = axe de longueur.
        panels (list): Panneaux candidats : dicts ``{"id", "name", "material", "group", "subgroup",
            "comment", "storey", "vertices"}``.
        openings (list): Ouvertures : dicts ``{"id", "name", "vertices"}``.
        options (dict, optional): Surcharge de DEFAULT_OPTIONS.
        storeys (dict, optional): ``{nom_étage: h_etage en m}`` (hauteur d'étage, plancher à plancher).

    Returns:
        dict: Données JSON-sérialisables (longueurs de plan en m, dimensions de panneaux en mm).
    """
    opt = dict(DEFAULT_OPTIONS)
    opt.update(options or {})
    tol = opt["tolerance"]
    keywords = [k.lower() for k in opt["panel_keywords"]]
    storeys = storeys or {}
    warnings, ignored = [], []

    frames = {}
    multi = len({w.get("building") for w in walls if w.get("building")}) > 1
    for wall in walls:
        frame = _wall_frame(wall)
        fallback = opt["default_storey"] or f"Niveau {frame['z'][0] / 1000:.2f} m"
        frame["storey"] = wall.get("storey") or _storey_label(wall.get("building"), fallback, multi)
        frames[wall["id"]] = frame

    # Face extérieure : opposée au centre de gravité en plan des parois du même étage
    centroids = {}
    for frame in frames.values():
        mid = _mid_plan(frame)
        centroids.setdefault(frame["storey"], []).append(mid)
    for frame in frames.values():
        pts = centroids[frame["storey"]]
        g = (sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts))
        mid = _mid_plan(frame)
        sign = 1 if _dot2((mid[0] - g[0], mid[1] - g[1]), frame["n"]) >= 0 else -1
        n_ext = (sign * frame["n"][0], sign * frame["n"][1])
        # Vue depuis l'extérieur, l'axe des abscisses va de gauche à droite : u = (-n_ext) x z
        u = (-n_ext[1], n_ext[0])
        (s0, s1), (t0, t1), (z0, z1) = _extent(frame["vertices"], frame["p0"], u, n_ext)
        frame.update({"u": u, "n": n_ext, "s": (s0, s1), "t": (t0, t1), "z": (z0, z1)})

    def locate(element):
        """Parois contenant le centre de l'élément (la plus proche du plan médian en premier)."""
        candidates = []
        for wid, f in frames.items():
            (s0, s1), (t0, t1), (z0, z1) = _extent(element["vertices"], f["p0"], f["u"], f["n"])
            cs, ct, cz = (s0 + s1) / 2, (t0 + t1) / 2, (z0 + z1) / 2
            if not (f["s"][0] - tol <= cs <= f["s"][1] + tol and f["z"][0] - tol <= cz <= f["z"][1] + tol):
                continue
            if not (f["t"][0] - tol <= ct <= f["t"][1] + tol):
                continue
            dist = abs(ct - (f["t"][0] + f["t"][1]) / 2)
            candidates.append((dist, wid, (s0, s1), (t0, t1), (z0, z1)))
        return sorted(candidates, key=lambda c: c[0])

    holes = {wid: [] for wid in frames}
    for op in openings:
        locs = locate(op)
        if locs:
            loc = locs[0]
            f = frames[loc[1]]
            holes[loc[1]].append(
                {
                    "id": op.get("id"),
                    "name": op.get("name"),
                    "s": (loc[2][0] - f["s"][0], loc[2][1] - f["s"][0]),
                    "z": (loc[4][0] - f["z"][0], loc[4][1] - f["z"][0]),
                }
            )

    wall_panels = {wid: [] for wid in frames}
    for p in panels:
        if keywords and not any(k in _text_of(p) for k in keywords):
            continue
        locs = locate(p)
        if not locs:
            ignored.append({"cadwork_id": p["id"], "name": p.get("name"), "reason": "hors paroi ossature"})
            continue
        # Aux jonctions en T, le centre d'un panneau peut aussi tomber dans la paroi perpendiculaire
        for _, wid, (s0, s1), (t0, t1), (z0, z1) in locs:
            thickness, b, h = t1 - t0, s1 - s0, z1 - z0
            if thickness <= opt["max_panel_thickness"] and thickness < min(b, h):
                break
        else:
            ignored.append(
                {"cadwork_id": p["id"], "name": p.get("name"), "reason": "non parallèle à la paroi ou trop épais"}
            )
            continue
        f = frames[wid]
        side = "Extérieur" if (t0 + t1) / 2 >= (f["t"][0] + f["t"][1]) / 2 else "Intérieur"
        wall_panels[wid].append(
            {
                "id": p["id"],
                "name": p.get("name"),
                "material": p.get("material"),
                "s": (s0 - f["s"][0], s1 - f["s"][0]),
                "z": (z0, z1),
                "b": b,
                "h": h,
                "thickness": thickness,
                "side": side,
            }
        )

    sys_walls, visual_systems = [], []
    wall_by_id = {w["id"]: w for w in walls}
    for wid, f in frames.items():
        L = f["s"][1] - f["s"][0]
        H = f["z"][1] - f["z"][0]
        profile = _top_profile(f, tol)
        gable = abs(profile[0][1] - profile[-1][1]) > tol or len(profile) > 2
        h_eave = min(profile[0][1], profile[-1][1])
        hole_intervals = [h["s"] for h in holes[wid]]
        segments = [
            (a, b)
            for a, b in _subtract_intervals((0.0, L), hole_intervals)
            if b - a >= opt["min_wall_length"]
        ]
        openings_out = [
            {
                "position": _round(h["s"][0] / 1000),
                "length": _round((h["s"][1] - h["s"][0]) / 1000),
                "z_position": _round(h["z"][0] / 1000),
                "height": _round((h["z"][1] - h["z"][0]) / 1000),
            }
            for h in holes[wid]
        ]

        # Un panneau traversant une ouverture n'est pas rejeté en entier : ses
        # portions situées dans chaque trumeau plein sont découpées et peuvent
        # contreventer ces trumeaux. Les portions dans l'emprise horizontale des
        # ouvertures restent non structurales car elles ne sont pas pleine hauteur.
        pieces_by_segment = [[] for _ in segments]
        unassigned = []
        for panel in wall_panels[wid]:
            assigned = []
            for segment_index, (a, b) in enumerate(segments):
                x0 = max(panel["s"][0], a)
                x1 = min(panel["s"][1], b)
                if x1 - x0 <= 1.0:
                    continue
                piece = dict(panel)
                piece["s"] = (x0, x1)
                piece["b"] = x1 - x0
                assigned.append((segment_index, piece))
            for piece_index, (segment_index, piece) in enumerate(assigned, 1):
                piece["piece_index"] = piece_index
                piece["piece_count"] = len(assigned)
                pieces_by_segment[segment_index].append(piece)
            if not assigned:
                unassigned.append(panel)

        sub_walls, weights, rejected_pieces = [], [], []
        for (_a, _b), inside in zip(segments, pieces_by_segment):
            if not inside:
                continue
            pos0 = min(p["s"][0] for p in inside)
            pos1 = max(p["s"][1] for p in inside)
            panels_out, rejected = _group_panels(
                inside, warnings, wall_by_id[wid].get("name"), tol,
                z_base=f["z"][0],
                # Pignon : continuité jugée jusqu'à l'égout (mode diaphragme d'étage) ; la couverture du
                # rampant est exportée à part pour le mode « Rampant contreventant ».
                wall_height=(lambda s, pr=profile, he=h_eave: min(_height_at(pr, s), he)) if gable else H,
                min_coverage=float(opt.get("min_vertical_coverage") or 0.8),
                full_height=(lambda s, pr=profile: _height_at(pr, s)) if gable else None)
            rejected_pieces.extend(rejected)
            if not panels_out:
                continue
            segment_ids = {panel_id for panel in panels_out for panel_id in panel["cadwork_ids"]}
            structural_inside = [p for p in inside if p["id"] in segment_ids]
            pos0 = min(p["s"][0] for p in structural_inside)
            pos1 = max(p["s"][1] for p in structural_inside)
            for p in structural_inside:
                weights.append((p["b"], (p["s"][0] + p["s"][1]) / 2))
            sub_walls.append(
                {"position": _round(pos0 / 1000), "l_MOB": _round((pos1 - pos0) / 1000), "panels": panels_out}
            )
        for p in unassigned:
            ignored.append({"cadwork_id": p["id"], "name": p["name"], "reason": "chevauche une ouverture"})

        structural_ids = {
            panel_id
            for wall in sub_walls
            for panel in wall["panels"]
            for panel_id in panel["cadwork_ids"]
        }
        panel_by_id = {p["id"]: p for p in wall_panels[wid]}
        visual_sources = list(unassigned)
        visual_seen = {p["id"] for p in visual_sources}
        for piece in rejected_pieces:
            pid = piece["id"]
            if pid in structural_ids or pid in visual_seen:
                continue
            visual_sources.append(panel_by_id[pid])
            visual_seen.add(pid)
            ignored.append({"cadwork_id": pid, "name": piece["name"], "reason": "hors pleine hauteur de mur"})

        non_structural = []
        for p in visual_sources:
            entry = _panel_entry([p], p["side"], z_base=f["z"][0])
            entry["key"] = f"{entry['key']}_vis"
            non_structural.append(entry)

        xc = sum(w * c for w, c in weights) / sum(w for w, _ in weights) if weights else L / 2
        origin = (f["p0"][0] + f["s"][0] * f["u"][0], f["p0"][1] + f["s"][0] * f["u"][1])
        t_mid = (f["t"][0] + f["t"][1]) / 2
        origin = (origin[0] + t_mid * f["n"][0], origin[1] + t_mid * f["n"][1])
        Xg, Yg = origin[0] + xc * f["u"][0], origin[1] + xc * f["u"][1]
        system_data = {
            "cadwork_id": wid,
            "name": wall_by_id[wid].get("name"),
            "etage": f["storey"],
            "h_etage": _round(storeys.get(f["storey"]) or H / 1000),
            "h_sys_MOB": _round(H / 1000),
            "gable": gable,
            "h_left": _round(profile[0][1] / 1000),
            "h_right": _round(profile[-1][1] / 1000),
            "top_profile": [[_round(s / 1000), _round(h / 1000)] for s, h in profile],
            "l_sys_MOB": _round(L / 1000),
            "wall_thickness": _round((f["t"][1] - f["t"][0]) / 1000),
            "Xg": _round(Xg / 1000),
            "Yg": _round(Yg / 1000),
            "x_origin": _round(origin[0] / 1000),
            "y_origin": _round(origin[1] / 1000),
            "alpha_sw": _round(math.degrees(math.atan2(f["u"][1], f["u"][0])) % 360, 2),
            "z_base": _round(f["z"][0] / 1000),
            "openings": openings_out,
            "non_structural_panels": non_structural,
            "walls": sub_walls,
        }
        if sub_walls and H < float(opt.get("min_wall_height") or 0.0):
            warnings.append(
                f"Paroi {wall_by_id[wid].get('name') or wid} : hauteur {_round(H, 0)} mm inférieure à "
                f"{opt.get('min_wall_height')} mm, non retenue en contreventement."
            )
            visual_systems.append(system_data)
        elif sub_walls:
            sys_walls.append(system_data)
        else:
            warnings.append(f"Paroi {wall_by_id[wid].get('name') or wid} : aucun panneau de contreventement retenu.")
            visual_systems.append(system_data)
    return {
        "format": FORMAT,
        "version": VERSION,
        "units": {"plan": "m", "panneaux": "mm"},
        "options": opt,
        "sys_walls": sys_walls,
        "visual_systems": visual_systems,
        "ignored": ignored,
        "warnings": warnings,
    }


def paroi_origin(sys_data: dict) -> tuple:
    """Extrémité gauche en plan (m) d'une paroi exportée.

    Exports v4 : ``x_origin``/``y_origin``. Exports antérieurs : déduite de ``Xg``/``Yg``, centre
    pondéré par la largeur de chaque panneau structural physique (même pondération que l'export).
    """
    if sys_data.get("x_origin") is not None and sys_data.get("y_origin") is not None:
        return float(sys_data["x_origin"]), float(sys_data["y_origin"])
    a = math.radians(float(sys_data.get("alpha_sw") or 0.0))
    u = (math.cos(a), math.sin(a))
    weights = []
    for wall in sys_data.get("walls", []):
        for panel in wall.get("panels", []):
            b = float(panel.get("b_panel") or 0.0) / 1000
            xs = panel.get("x_positions")
            if not isinstance(xs, list) or not xs:
                weights = None
                break
            weights.extend((b, float(x) / 1000 + b / 2) for x in xs)
        if weights is None:
            break
    if not weights:
        # Export v1 : positions de panneaux inconnues, pondération par la longueur des murs.
        weights = [
            (float(w.get("l_MOB") or 0.0), float(w.get("position") or 0.0) + float(w.get("l_MOB") or 0.0) / 2)
            for w in sys_data.get("walls", [])
        ]
    total = sum(w for w, _ in weights)
    xc = sum(w * c for w, c in weights) / total if total else float(sys_data.get("l_sys_MOB") or 0.0) / 2
    return float(sys_data.get("Xg") or 0.0) - xc * u[0], float(sys_data.get("Yg") or 0.0) - xc * u[1]


def _mid_plan(frame):
    s = (frame["s"][0] + frame["s"][1]) / 2
    t = (frame["t"][0] + frame["t"][1]) / 2
    return (
        frame["p0"][0] + s * frame["u"][0] + t * frame["n"][0],
        frame["p0"][1] + s * frame["u"][1] + t * frame["n"][1],
    )


def _vertical_chains(col, tol):
    """Sous-colonnes verticales sans rupture supérieure à la tolérance."""
    chains, current = [], []
    end = None
    for panel in col:
        if current and panel["z"][0] > end + tol:
            chains.append(current)
            current = []
        current.append(panel)
        end = panel["z"][1] if end is None else max(end, panel["z"][1])
    if current:
        chains.append(current)
    return chains


def _top_profile(frame, tol):
    """Profil supérieur de la paroi [(s, h)] en mm depuis son extrémité gauche et sa base."""
    s0, s1 = frame["s"]
    z0 = frame["z"][0]
    pts = []
    for v in frame["vertices"]:
        s = _dot2((v[0] - frame["p0"][0], v[1] - frame["p0"][1]), frame["u"]) - s0
        pts.append((s, v[2] - z0))
    L = s1 - s0

    def edge(target):
        near = [h for s, h in pts if abs(s - target) <= tol]
        return max(near) if near else max(h for _, h in pts)

    h_left, h_right = edge(0.0), edge(L)
    top = max(h for _, h in pts)
    profile = [(0.0, h_left)]
    if top > max(h_left, h_right) + tol:
        crest = sorted(s for s, h in pts if h >= top - tol)
        profile.extend([(crest[0], top), (crest[-1], top)] if crest[-1] - crest[0] > tol else [(crest[0], top)])
    profile.append((L, h_right))
    return profile


def _height_at(profile, s):
    """Hauteur locale (mm) du profil supérieur à l'abscisse s."""
    if s <= profile[0][0]:
        return profile[0][1]
    for (sa, ha), (sb, hb) in itertools.pairwise(profile):
        if sa <= s <= sb:
            return ha if sb - sa < 1e-9 else ha + (hb - ha) * (s - sa) / (sb - sa)
    return profile[-1][1]


def _covers_wall_height(chain, wall_height, tol, min_coverage):
    """Chaîne verticale continue couvrant suffisamment la hauteur (locale, si callable) de la paroi."""
    if wall_height is None:
        return True
    if not chain:
        return False
    if callable(wall_height):
        wall_height = wall_height(sum((p["s"][0] + p["s"][1]) / 2 for p in chain) / len(chain))
    span = max(p["z"][1] for p in chain) - min(p["z"][0] for p in chain)
    return span + tol >= wall_height * min_coverage


def _group_panels(panels, warnings, wall_label, tol, z_base=0.0, wall_height=None, min_coverage=0.8,
                  full_height=None):
    """Regroupe les panneaux structuraux d'un trumeau et renvoie aussi les panneaux hors pleine hauteur.

    ``full_height`` (pignon) : profil complet du rampant ; chaque panneau reçoit ``covers_rampant``,
    vrai si sa pile couvre aussi la hauteur locale sous le rampant.
    """
    out, rejected = [], []
    for side in ("Extérieur", "Intérieur"):
        columns = []
        for p in sorted((p for p in panels if p["side"] == side), key=lambda p: (p["s"][0], p["z"][0])):
            for col in columns:
                ref = col[0]
                overlap = min(ref["s"][1], p["s"][1]) - max(ref["s"][0], p["s"][0])
                stacked = all(p["z"][0] >= q["z"][1] - tol or p["z"][1] <= q["z"][0] + tol for q in col)
                if overlap > 0.5 * min(ref["b"], p["b"]) and stacked:
                    col.append(p)
                    break
            else:
                columns.append([p])
        singles = {}
        for col in columns:
            col.sort(key=lambda p: p["z"][0])
            for chain in _vertical_chains(col, tol):
                if not _covers_wall_height(chain, wall_height, tol, min_coverage):
                    rejected.extend(chain)
                    continue
                covers = (_covers_wall_height(chain, full_height, tol, min_coverage)
                          if full_height is not None else None)
                if len(chain) == 1:
                    p = chain[0]
                    key = (round(p["h"]), round(p["b"]), round(p["thickness"], 1), p.get("material"), covers)
                    singles.setdefault(key, []).append(p)
                    continue
                if len(chain) > 2:
                    warnings.append(
                        f"Paroi {wall_label} : pile de {len(chain)} panneaux, seuls les deux premiers sont liés (on_top_of)."
                    )
                below = None
                for i, p in enumerate(chain):
                    entry = _panel_entry([p], side, z_base=z_base, covers=covers)
                    if i == 1:
                        entry["on_top_of"] = below
                    out.append(entry)
                    below = entry["key"]
        for key, group in singles.items():
            out.append(_panel_entry(group, side, z_base=z_base, covers=key[-1]))
    return out, rejected


def _panel_entry(group, side, z_base=0.0, covers=None):
    p = group[0]
    piece_suffix = f"_{p['piece_index']}" if p.get("piece_count", 1) > 1 else ""
    entry = {
        "key": f"cw{p['id']}{piece_suffix}",
        "cadwork_ids": [g["id"] for g in group],
        "position_panel": side,
        "h_panel": _round(p["h"], 1),
        "b_panel": _round(p["b"], 1),
        "number": len(group),
        "thickness": _round(p["thickness"], 1),
        "material": p.get("material"),
        # Position exacte dans la paroi ossature exportée, en mm. L'abscisse est
        # mesurée depuis l'extrémité gauche de la paroi (vue extérieure) et
        # l'altitude depuis le bas de la paroi. Les listes x/z_positions ont
        # un élément par panneau physique regroupé dans ``number``.
        "x_panel": _round(min(g["s"][0] for g in group), 1),
        "z_panel": _round(min(g["z"][0] - z_base for g in group), 1),
        "x_positions": [_round(g["s"][0], 1) for g in group],
        "z_positions": [_round(g["z"][0] - z_base, 1) for g in group],
        "on_top_of": None,
    }
    if covers is not None:
        entry["covers_rampant"] = bool(covers)
    return entry


# ----------------------------------------------------------------------
# Lecture du modèle Cadwork (exécuté dans Cadwork 3D)
# ----------------------------------------------------------------------


def _pt(p):
    return (float(p[0]), float(p[1]), float(p[2]))


def _storey_label(building, storey, multi):
    """Nom d'étage unique : préfixé par le bâtiment BIM si le modèle en contient plusieurs."""
    return f"{building} / {storey}" if multi and building and storey else storey


def _storey_heights(bc, storey_names, multi=False):
    """Hauteurs d'étage (m) déduites des altitudes BIM, par bâtiment (licence IFC requise, sinon dict vide)."""
    try:
        heights = {}
        for building in bc.get_all_buildings():
            levels = sorted((bc.get_storey_height(building, s), s) for s in bc.get_all_storeys(building))
            for (z, name), (z_up, _) in itertools.pairwise(levels):
                label = _storey_label(building, name, multi)
                if label in storey_names:
                    heights[label] = (z_up - z) / 1000
        return heights
    except Exception:  # noqa: BLE001 - API Cadwork : licence IFC absente, etc.
        return {}


def collect_from_cadwork(options: dict | None = None) -> dict:
    """Lit la sélection active (ou les éléments visibles) dans Cadwork et construit l'export MOB."""
    import attribute_controller as ac
    import cadwork  # enregistre point_3d, sans quoi pybind ne peut convertir les retours de l'API
    import element_controller as ec
    import geometry_controller as gc

    try:
        import bim_controller as bc
    except ImportError:
        bc = None

    ids = ec.get_active_identifiable_element_ids() or ec.get_visible_identifiable_element_ids()
    walls, panels, openings = [], [], []
    for eid in ids:
        kind = (
            "wall" if ac.is_framed_wall(eid) else "opening" if ac.is_opening(eid) else "panel" if ac.is_panel(eid) else None
        )
        if kind is None:
            continue
        base = {"id": int(eid), "name": ac.get_name(eid), "vertices": [_pt(v) for v in gc.get_element_vertices(eid)]}
        if not base["vertices"]:
            continue
        base["storey"] = bc.get_storey(eid) if bc else ""
        base["building"] = bc.get_building(eid) if bc else ""
        if kind == "wall":
            base["xl"] = _pt(gc.get_xl(eid))
            walls.append(base)
        elif kind == "opening":
            openings.append(base)
        else:
            base.update(
                {
                    "material": ac.get_element_material_name(eid),
                    "group": ac.get_group(eid),
                    "subgroup": ac.get_subgroup(eid),
                    "comment": ac.get_comment(eid),
                }
            )
            panels.append(base)
    multi = len({w["building"] for w in walls}) > 1
    for w in walls:
        w["storey"] = _storey_label(w["building"], w["storey"], multi)
    storeys = _storey_heights(bc, {w["storey"] for w in walls}, multi) if bc else {}
    return build_mob_export(walls, panels, openings, options=options, storeys=storeys)


def export_from_cadwork(path: str | None = None, options: dict | None = None) -> str:
    """Exporte les MOB du modèle Cadwork ouvert dans un fichier JSON lisible par MOB.load_cadwork_data.

    Args:
        path (str, optional): Fichier de destination. Si None, une boîte de dialogue Cadwork s'ouvre.
        options (dict, optional): Surcharge de DEFAULT_OPTIONS.

    Returns:
        str: Chemin du fichier écrit (chaîne vide si annulé).
    """
    import utility_controller as uc

    data = collect_from_cadwork(options)
    data["source"] = uc.get_3d_file_path()
    if not path:
        path = uc.get_new_user_file_from_dialog("JSON (*.json)")
    if not path:
        return ""
    if not path.lower().endswith(".json"):
        path += ".json"
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=4, ensure_ascii=False)
    n_walls = sum(len(s["walls"]) for s in data["sys_walls"])
    n_panels = sum(len(w["panels"]) for s in data["sys_walls"] for w in s["walls"])
    msg = f"ourocode : {len(data['sys_walls'])} parois, {n_walls} murs, {n_panels} panneaux exportés -> {path}"
    if data["warnings"]:
        msg += f" ({len(data['warnings'])} avertissement(s))"
    uc.print_message(msg, 1, 1)
    return path


if __name__ == "__main__":
    export_from_cadwork()
