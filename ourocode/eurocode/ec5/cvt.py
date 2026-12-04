#! env\Scripts\python.exe
# Encoding in UTF-8 by Anthony PARISOT
import logging
import re
from math import sqrt, radians, cos, sin, floor
from copy import deepcopy
import pandas as pd
import numpy as np
import forallpeople as si

si.environment("structural")
from ourocode.eurocode.core._renderer import handcalc

from ourocode.eurocode.core.batiment import Batiment
from ourocode.eurocode.ec5.assemblage import Assemblage

logger = logging.getLogger(__name__)


class MOB(Batiment):
    CRITERE_ELS = 200
    RATIO_KU_KSER = 2 / 3  # Ku = 2/3 Kser, EN 1995-1-1 §2.2.2(1)b
    GAMMA_G_INF = 0.9  # charge permanente favorable, équilibre statique EQU (EN 1990 tab. A1.2(A))
    RECOUVREMENT_MIN = 0.5  # recouvrement vertical minimal entre murs superposés (part du mur le plus court)
    TOL_ALIGNEMENT = 0.2  # écart maximal en m entre les axes de deux murs superposés
    POSITION_PANEL = ("Extérieur", "Intérieur")
    MODE_PIGNON = ("Diaphragme à l'étage", "Rampant contreventant")
    COEFF_DOUBLE_PANEL = {
        "Non": 1,
        "Panneau et organe identiques": 1,
        "Panneau différent & glissement identique": 0.75,
        "Panneau différent & glissement différent": 0.5,
    }

    def __init__(self, connecteurs_int: object = None, connecteurs_ext: object = None, **kwargs):
        """Initialise un système de murs à ossature bois (MOB) selon l'EN 1995-1-1 §9.2.4 méthode A.

        Un système MOB est composé de plusieurs murs de contreventement (interrompus par portes/fenêtres),
        eux-mêmes constitués de plusieurs panneaux. Le workflow recommandé est :

        1. Instancier MOB avec les connecteurs.
        2. Ajouter les systèmes de mur via add_sys_wall.
        3. Ajouter les murs internes via add_wall_to_sys.
        4. Ajouter les panneaux via add_panel_to_wall.
        5. (Optionnel) Ajouter des murs béton (refends) via add_concrete_wall.
        6. Calculer les efforts via calculate_loads_and_deformations ou en fournissant Fv_Ed directement dans add_sys_wall.
        7. Récupérer les taux de vérification via taux_walls et taux_ancrage, la torsion via synthese_torsion.
        8. Visualiser la vue en plan via show_plan.

        Cette classe ne calcule pas les montants au flambement ni la compression perpendiculaire
        sur la lisse basse : utiliser Barre et les classes de vérification EC5_Element_droit.

        Args:
            connecteurs_int (Agrafe | Pointe, optional): Connecteur intérieur (panneau face intérieure)
                issu du module EC5_Assemblage. Instancier avec n_file=1 et n=1. Defaults to None.
            connecteurs_ext (Agrafe | Pointe, optional): Connecteur extérieur (panneau face extérieure)
                issu du module EC5_Assemblage. Instancier avec n_file=1 et n=1. Defaults to None.
            **kwargs: Arguments transmis à la classe parent Batiment.
        """
        super().__init__(**kwargs)
        self._connecteurs = {"Intérieur": connecteurs_int, "Extérieur": connecteurs_ext}
        self._data_MOB = {}
        self._data_connecteurs = {}
        self._data_concrete = {}
        self._list_on_top_of = []
        self.continuite_verticale = False
        self._eff_centers = {}
        self._setup_MOB()

    def _setup_MOB(self):
        """Initialise les matériaux, sections et valeurs de calcul pour les murs à ossature bois."""
        for position, connecteur in self._connecteurs.items():
            if connecteur is None:
                continue
            effet_corde = False
            if connecteur.type_organe in [
                "Tirefond",
                "Pointe carrée lisse",
                "Pointe circulaire lisse",
                "Autres pointes",
            ]:
                connecteur.Fax_Rk()
                effet_corde = True
            Fvrk = connecteur.FvRk(effet_corde=effet_corde)
            Kser = connecteur.Kser()
            self._data_connecteurs[position] = {"Ff,Rk": Fvrk[1], "Kser": Kser[1]}

    def _get_all_sys_walls_names(self):
        """Retourne la liste de tous les noms des systèmes de mur."""
        data = []
        for etage, sys in self.data.items():
            for sys_name in sys.keys():
                data.append(sys_name)
        return data

    # ------------------------------------------------------------------
    # Outils internes : étages, unités, solveur diaphragme rigide
    # ------------------------------------------------------------------

    @staticmethod
    def _val(x) -> float:
        """Retourne la valeur SI (float) d'une grandeur Physical, ou la valeur telle quelle."""
        return float(getattr(x, "value", x))

    @classmethod
    def _distribute_force_by_stiffness(cls, force, stiffness, total_stiffness):
        """Répartit une force par raideur en calculant d'abord un ratio sans dimension."""
        total = cls._val(total_stiffness)
        if not total:
            return 0 * si.N
        return force * (cls._val(stiffness) / total)

    @classmethod
    def _ratio_percent(cls, action, resistance) -> float:
        """Taux action/résistance en %, infini si la résistance est nulle.

        Un élément sans raideur ni résistance (ex. trumeau trop élancé) n'attire aucun effort
        dans la répartition par raideur : son taux est nul et non infini. Un effort non calculé
        (NaN, étage non résolu) reste infini pour ne pas masquer une vérification manquante.
        """
        if cls._val(resistance) == 0:
            if abs(cls._val(action)) < 1e-9:
                return 0.0
            return float("inf")
        return round(abs(action * 100 / resistance), 2)

    def _all_floors(self) -> list:
        """Retourne la liste ordonnée des étages contenant des MOB ou des murs béton."""
        floors = list(self.data.keys())
        for wall in self.data_concrete_walls.values():
            if wall["Etage"] not in floors:
                floors.append(wall["Etage"])
        return floors

    def _resolve_etage(self, etage=None) -> str:
        """Résout l'étage demandé en recherchant RDC ou R+x dans les libellés BIM."""
        floors = self._all_floors()
        if etage is None or isinstance(etage, (tuple, list)):
            for e in etage or []:
                if e in floors:
                    return e
            return floors[0] if floors else None
        if etage in floors:
            return etage
        if len(floors) == 1:
            return floors[0]

        floor_pattern = r"(?<![A-Za-z0-9])(?:RDC|R\+\d+)(?![A-Za-z0-9])"
        requested_match = re.search(floor_pattern, str(etage), flags=re.IGNORECASE)
        if not requested_match:
            return etage
        requested = requested_match.group(0).lower()
        matches = []
        for floor in floors:
            floor_match = re.search(floor_pattern, str(floor), flags=re.IGNORECASE)
            if floor_match and floor_match.group(0).lower() == requested:
                matches.append(floor)
        return matches[0] if len(matches) == 1 else etage

    @staticmethod
    def _solve_diaphragm(elements: list, Fx: float, Fy: float, XF: float, YF: float, e_acc: float = 0) -> dict:
        """Résout l'équilibre d'un diaphragme rigide sur appuis élastiques (murs de contreventement).

        Chaque élément i est défini par (x_i, y_i, alpha_i, K_i) en unités SI (m, rad, N/m) :
        il ne reprend un effort que dans son plan (direction (cos alpha, sin alpha)).
        Inconnues : translations (u, v) et rotation theta (anti-horaire) de l'origine du repère.
        Déplacement dans le plan de l'élément : delta_i = u cos(a) + v sin(a) + theta * d_i,
        avec d_i = x_i sin(a) - y_i cos(a) le bras de levier signé de l'élément.

        Args:
            elements (list): Liste de tuples (x, y, alpha, K) en SI.
            Fx, Fy (float): Composantes de la force résultante en N.
            XF, YF (float): Point d'application de la force en m.
            e_acc (float): Excentricité accidentelle en m (enveloppe des cas +e_acc et -e_acc).

        Returns:
            dict: delta (m), F (N) par élément, centre de raideur xO, yO, raideurs Kx, Ky, K_theta (au CR),
                rayons de torsion r_x, r_y, excentricités ex, ey, translations u, v et rotation theta du cas de base.
        """
        arr = np.asarray(elements, dtype=float).reshape(-1, 4)
        x, y, al, K = arr.T
        c, s = np.cos(al), np.sin(al)
        d = x * s - y * c
        A, B, C = (K * c * c).sum(), (K * c * s).sum(), (K * s * s).sum()
        D, E, G = (K * c * d).sum(), (K * s * d).sum(), (K * d * d).sum()
        det = A * C - B**2
        if len(arr) < 3 or det <= 1e-9 * (A + C) ** 2:
            raise ValueError(
                "Contreventement instable : il faut au moins 3 murs non tous parallèles "
                "et non concourants pour reprendre les translations et la torsion."
            )
        xO = (A * E - B * D) / det
        yO = (B * E - C * D) / det
        d_cr = d - (xO * s - yO * c)
        K_theta = (K * d_cr**2).sum()
        M3 = np.array([[A, B, D], [B, C, E], [D, E, G]])
        if abs(np.linalg.det(M3)) <= 1e-12 * (A + C) * G:
            raise ValueError("Contreventement instable en torsion : tous les murs concourent en un point.")

        F_res = np.hypot(Fx, Fy)
        cases = []
        for sign in [0] if not e_acc else [1, -1]:
            Mz = XF * Fy - YF * Fx + sign * F_res * e_acc
            u, v, theta = np.linalg.solve(M3, [Fx, Fy, Mz])
            cases.append((u, v, theta, u * c + v * s + theta * d))
        deltas = np.array([case[3] for case in cases])
        idx = np.abs(deltas).argmax(axis=0)
        delta = deltas[idx, np.arange(len(arr))]
        u, v, theta, _ = cases[0]
        return {
            "delta": delta,
            "F": K * delta,
            "xO": xO,
            "yO": yO,
            "Kx": A,
            "Ky": C,
            "K_theta": K_theta,
            "r_x": sqrt(K_theta / C) if C else float("inf"),
            "r_y": sqrt(K_theta / A) if A else float("inf"),
            "ex": XF - xO,
            "ey": YF - yO,
            "u": u,
            "v": v,
            "theta": theta,
        }

    def _init_loads_frames(self):
        """Crée (ou complète) les tableaux d'efforts en conservant les résultats des autres étages."""
        frames = {
            "data_sys_walls_loads": (self._get_all_sys_walls_names(), ["Étage", "delta,v,Ed,i ELS", "Fv,Ed,i ELU"]),
            "data_walls_loads": (list(self.data_walls.keys()), ["Étage", "Fv,Ed,i ELU", "Ft,Ed,i ELU (soulèvement)"]),
            "data_panels_loads": (list(self.data_panels.keys()), ["Étage", "Fv,Ed,i ELU"]),
            "data_concrete_loads": (
                list(self.data_concrete_walls.keys()),
                ["Étage", "delta,v,Ed,i ELS", "Fv,Ed,i ELU", "M,base,Ed ELU"],
            ),
        }
        for attr, (index, columns) in frames.items():
            df = getattr(self, attr, None)
            if df is None:
                df = pd.DataFrame(index=index, columns=columns, dtype=object)
            else:
                df = df.reindex(index).astype(object)
            setattr(self, attr, df)
        if getattr(self, "data_torsion", None) is None:
            self.data_torsion = pd.DataFrame(
                columns=["xO", "yO", "ex", "ey", "Kx", "Ky", "K_theta", "r_x", "r_y", "theta ELS", "xO ELU", "yO ELU"],
                dtype=object,
            )
            self.data_torsion.index.name = "Étage"

    def calculate_loads_and_deformations(
        self,
        Fw_Ed_ELS: si.kN,
        Fw_Ed_ELU: si.kN,
        XFw: si.m = 0,
        YFw: si.m = 0,
        alpha_Fw: float = 0,
        etage: str = Batiment.ETAGE,
        e_acc: si.m = 0,
    ) -> "pd.DataFrame":
        """Calcule les efforts de contreventement et les déformations par système de mur (diaphragme rigide).

        Répartit l'effort global de contreventement entre les systèmes de mur MOB et les murs béton
        (voir add_concrete_wall) en fonction de leurs raideurs dans leur plan et de leurs positions
        par rapport au centre de raideur (centre de torsion), selon la méthode AQCEN MOB généralisée
        (résolution matricielle u, v, theta). Nécessite que le diaphragme (plancher ou toiture) soit
        considéré parfaitement rigide (faibles ouvertures et trémies). Chaque étage est traité
        indépendamment (pas de couplage vertical des refends).

        Deux répartitions sont réalisées :

        - ELS : raideurs Kser des MOB et raideur des murs béton -> déplacements delta,v,Ed,i ELS ;
        - ELU : raideurs Ku = 2/3 Kser des MOB (EN 1995-1-1 §2.2.2(1)b, RATIO_KU_KSER) et raideur
          inchangée des murs béton -> efforts Fv,Ed,i ELU sous Fw_Ed_ELU.

        Pour un contreventement uniquement bois, la répartition ELU est proportionnelle à la
        répartition ELS ; en présence de murs béton, ceux-ci reprennent une part plus importante à l'ELU.

        Args:
            Fw_Ed_ELS (float): Force résultante de contreventement à l'ELS en kN, au niveau de l'étage.
            Fw_Ed_ELU (float): Force résultante de contreventement à l'ELU en kN, au niveau de l'étage.
            XFw (float): Coordonnée X de la force résultante depuis l'origine du repère cartésien
                du calculateur, en m. Defaults to 0.
            YFw (float): Coordonnée Y de la force résultante depuis l'origine du repère cartésien
                du calculateur, en m. Defaults to 0.
            alpha_Fw (float): Angle d'application de la force résultante par rapport au repère cartésien,
                en degrés dans le sens trigonométrique (sens inverse des aiguilles d'une montre). Defaults to 0.
            etage (str): Nom de l'étage où s'applique la force résultante. Defaults to premier étage.
            e_acc (float): Excentricité accidentelle en m (ex. 0,05 x dimension du bâtiment perpendiculaire
                à l'action, EN 1998-1 §4.3.2). Si non nulle, les cas +e_acc et -e_acc sont enveloppés
                (effort maximal en valeur absolue par mur). Defaults to 0.

        Returns:
            pd.DataFrame: Tableau des efforts et déplacements par système de mur avec les colonnes
                ["Étage", "delta,v,Ed,i ELS", "Fv,Ed,i ELU"]. Les résultats des murs béton sont dans
                data_concrete_loads et les caractéristiques de torsion dans data_torsion.
        """
        if not Fw_Ed_ELS:
            raise ValueError("Fw_Ed_ELS doit être non nul.")
        etage = self._resolve_etage(etage)
        F_ELS = Fw_Ed_ELS * 1e3
        F_ELU = Fw_Ed_ELU * 1e3
        alpha_Fw_rad = radians(alpha_Fw)

        Ks = self.get_Kser_wall()
        self._init_loads_frames()

        # Éléments résistants de l'étage : (type, nom, x, y, alpha, K ELS, K ELU) en SI
        elements = []
        for sys_name, sys_wall in self.data.get(etage, {}).items():
            K = self._val(Ks.loc[sys_name, "Kser système de mur"])
            if K > 0:
                Xg, Yg = self._eff_centers.get(
                    sys_name, (self._val(sys_wall.get("Xg", 0)), self._val(sys_wall.get("Yg", 0)))
                )
                elements.append(
                    (
                        "MOB",
                        sys_name,
                        Xg,
                        Yg,
                        radians(sys_wall.get("alpha_sw", 0)),
                        K,
                        K * self.RATIO_KU_KSER,
                    )
                )
        for name, wall in self.data_concrete_walls.items():
            if wall["Etage"] == etage:
                elements.append(
                    (
                        "Béton",
                        name,
                        self._val(wall["X"]),
                        self._val(wall["Y"]),
                        radians(wall["alpha"]),
                        self._val(wall["Kser"]),
                        self._val(wall["Kser"]),
                    )
                )
        if not elements:
            raise ValueError(f"Aucun élément de contreventement raide trouvé pour l'étage {etage}.")

        res = self._solve_diaphragm(
            [e[2:6] for e in elements],
            F_ELS * cos(alpha_Fw_rad),
            F_ELS * sin(alpha_Fw_rad),
            XFw,
            YFw,
            e_acc,
        )
        res_ELU = self._solve_diaphragm(
            [(*e[2:5], e[6]) for e in elements],
            F_ELU * cos(alpha_Fw_rad),
            F_ELU * sin(alpha_Fw_rad),
            XFw,
            YFw,
            e_acc,
        )
        self.data_torsion.loc[etage] = [
            res["xO"] * si.m,
            res["yO"] * si.m,
            res["ex"] * si.m,
            res["ey"] * si.m,
            res["Kx"] * si.N / si.m,
            res["Ky"] * si.N / si.m,
            res["K_theta"] * si.N * si.m,
            res["r_x"] * si.m,
            res["r_y"] * si.m,
            res["theta"],
            res_ELU["xO"] * si.m,
            res_ELU["yO"] * si.m,
        ]
        self._last_load = {
            "Etage": etage,
            "Fw_Ed_ELS": Fw_Ed_ELS,
            "Fw_Ed_ELU": Fw_Ed_ELU,
            "XFw": XFw,
            "YFw": YFw,
            "alpha_Fw": alpha_Fw,
            "e_acc": e_acc,
        }

        for (kind, name, *_), delta, F in zip(elements, res["delta"], res_ELU["F"]):
            Fv_ELU = F * si.N
            if kind == "Béton":
                h = self.data_concrete_walls[name]["Hauteur"]
                self.data_concrete_loads.loc[name] = [etage, delta * si.m, Fv_ELU, Fv_ELU * h]
                continue

            self.data_sys_walls_loads.loc[name] = [etage, delta * si.m, Fv_ELU]
            Ksw = Ks.loc[name, "Kser système de mur"]
            for wall_name, wall in self.data[etage][name]["Murs"].items():
                Kw = self.data_Kser_walls.loc[wall_name, "Kser mur"]
                # Un système sans raideur n'attire aucun effort (évite 0/0 = NaN).
                Fv_wall = self._distribute_force_by_stiffness(Fv_ELU, Kw, Ksw)
                self.data_walls_loads.loc[wall_name, "Étage"] = etage
                self.data_walls_loads.loc[wall_name, "Fv,Ed,i ELU"] = Fv_wall
                # traction dans le montant d'extrémité
                self.data_walls_loads.loc[wall_name, "Ft,Ed,i ELU (soulèvement)"] = self._FtEd(wall_name)

                for panel_name, panel in wall["Panneaux"].items():
                    if not panel["Contreventement"]:
                        continue
                    Kp = self.data_Kser_panels.loc[panel_name, "Kser,p unit."]
                    self.data_panels_loads.loc[panel_name, "Étage"] = etage
                    self.data_panels_loads.loc[panel_name, "Fv,Ed,i ELU"] = (
                        self._distribute_force_by_stiffness(Fv_wall, Kp, Kw)
                    )

        active_sys = {name for kind, name, *_ in elements if kind == "MOB"}
        for sys_name, sys_wall in self.data.get(etage, {}).items():
            if sys_name in active_sys:
                continue
            self.data_sys_walls_loads.loc[sys_name] = [etage, np.nan, 0 * si.N]
            for wall_name in sys_wall["Murs"]:
                self.data_walls_loads.loc[wall_name] = [etage, 0 * si.N, 0 * si.N]

        return self.data_sys_walls_loads

    # ─── Continuité verticale et descente des efforts ─────────────────────

    def _floors_bottom_up(self, floors: list = None) -> list:
        """Étages MOB du bas vers le haut : ordre donné, sinon altitude, sinon RDC/R+x/R-x, sinon ordre de saisie."""
        existing = list(self.data.keys())
        if floors:
            ordered = [f for f in floors if f in existing]
            return ordered + [f for f in existing if f not in ordered]
        altitudes = {}
        for floor in existing:
            z = [self._val(s["Altitude"]) for s in self.data[floor].values() if s.get("Altitude") is not None]
            if z:
                altitudes[floor] = min(z)
        if len(altitudes) == len(existing):
            return sorted(existing, key=lambda f: altitudes[f])

        def level(index_floor):
            index, floor = index_floor
            match = re.search(r"(?<![A-Za-z0-9])(RDC|R([+-])(\d+))(?![A-Za-z0-9])", str(floor), flags=re.IGNORECASE)
            if not match:
                return (1, index, 0)
            if match.group(1).upper() == "RDC":
                return (0, 0, index)
            n = int(match.group(3))
            return (0, n if match.group(2) == "+" else -n, index)

        if all(level(item)[0] == 0 for item in enumerate(existing)):
            return [f for _, f in sorted(enumerate(existing), key=level)]
        if len(existing) > 1:
            logger.warning(
                "MOB : ordre des étages indéterminé (ni altitude, ni RDC/R+x), ordre de saisie retenu : %s.",
                existing,
            )
        return existing

    def _plan_walls(self) -> tuple:
        """Segments en plan des murs et des systèmes de mur (repère global, m), avec la raideur brute."""
        walls, systems = {}, {}
        for etage, sys in self.data.items():
            for sys_name, sys_wall in sys.items():
                geo = self._sys_wall_geometry(sys_name, sys_wall)
                alpha = radians(sys_wall.get("alpha_sw", 0))
                systems[sys_name] = (etage, alpha, geo["to_global"](0), geo["to_global"](geo["length"]))
                for wall_name, (p0, p1) in geo["walls"].items():
                    walls[wall_name] = (etage, alpha, p0, p1, sys_name)
        return walls, systems

    def _overlap(self, seg_a: tuple, seg_b: tuple) -> tuple:
        """Recouvrement (m) et sens relatif (+1/-1) de deux segments en plan alignés, (0, 1) sinon."""
        alpha_a, a0, a1 = seg_a
        alpha_b, b0, b1 = seg_b
        if abs(sin(alpha_a - alpha_b)) > 0.05:
            return 0.0, 1
        ux, uy = cos(alpha_a), sin(alpha_a)
        mid = ((b0[0] + b1[0]) / 2, (b0[1] + b1[1]) / 2)
        if abs((mid[0] - a0[0]) * uy - (mid[1] - a0[1]) * ux) > self.TOL_ALIGNEMENT:
            return 0.0, 1

        def t(p):
            return (p[0] - a0[0]) * ux + (p[1] - a0[1]) * uy

        ta = sorted((t(a0), t(a1)))
        tb = sorted((t(b0), t(b1)))
        return max(0.0, min(ta[1], tb[1]) - max(ta[0], tb[0])), (1 if cos(alpha_a - alpha_b) > 0 else -1)

    def vertical_continuity(self, floors: list | None = None) -> "pd.DataFrame":
        """Analyse la continuité verticale des murs MOB et la descente des efforts vers les fondations.

        Un mur n'est contreventant que s'il est continu sur toute la hauteur du bâtiment :

        - à chaque étage inférieur, un mur aligné le recouvre (au moins RECOUVREMENT_MIN du plus court) ;
        - à chaque étage supérieur où la paroi se prolonge au droit du mur, un mur le recouvre aussi :
          une ouverture à un étage interrompt la file de contreventement sur toute la hauteur.

        Le cisaillement et le soulèvement d'un mur sont transmis au(x) mur(s) recouvert(s) de l'étage inférieur.

        Args:
            floors (list, optional): Étages du bas vers le haut. Par défaut RDC, R+1… ou l'ordre de saisie.

        Returns:
            pd.DataFrame: Tableau data_continuity indexé par mur, colonnes
                ["Étage", "Continu", "Motif", "Murs inférieurs"].
        """
        if not hasattr(self, "data_Kser_walls"):
            flag, self.continuite_verticale = self.continuite_verticale, False
            self.get_Kser_wall()
            self.continuite_verticale = flag
        order = self._floors_bottom_up(floors)
        walls, systems = self._plan_walls()
        by_floor = {e: [w for w, v in walls.items() if v[0] == e] for e in order}
        lengths = {w: self._val(self.data_walls[w]["Longueur"]) for w in walls}

        K_raw = getattr(self, "_Kser_walls_raw", None)
        if K_raw is None:
            K_raw = self.data_Kser_walls["Kser mur"]

        def overlapping(wall_name, etage, bracing_only=False):
            _, alpha, p0, p1, _ = walls[wall_name]
            out = []
            for other in by_floor.get(etage, []):
                if bracing_only and not self._val(K_raw.get(other, 0)):
                    continue
                _o_etage, o_alpha, o0, o1, _ = walls[other]
                overlap, sign = self._overlap((alpha, p0, p1), (o_alpha, o0, o1))
                if overlap > 1e-6:
                    out.append((other, overlap, sign))
            return out

        def covering(wall_name, etage, bracing_only=False):
            # Le mur doit être recouvert sur au moins RECOUVREMENT_MIN de SA longueur : un trumeau étroit
            # sous une large ouverture ne suffit pas à porter le mur supérieur.
            out = overlapping(wall_name, etage, bracing_only)
            total = sum(o for _, o, _ in out)
            return out if total >= self.RECOUVREMENT_MIN * lengths[wall_name] - 1e-9 else []

        def paroi_above(wall_name, etage):
            _, alpha, p0, p1, _ = walls[wall_name]
            return any(
                s_etage == etage and self._overlap((s_alpha, s0, s1), (alpha, p0, p1))[0] > 1e-6
                for s_etage, s_alpha, s0, s1 in systems.values()
            )

        self.data_continuity = pd.DataFrame(columns=["Étage", "Continu", "Motif", "Murs inférieurs"], dtype=object)
        self.data_continuity.index.name = "Mur"
        self._wall_transfers = {}
        self._wall_supports = {}
        for i, etage in enumerate(order):
            for wall_name in by_floor[etage]:
                motif = ""
                for below in order[:i]:
                    if not covering(wall_name, below, bracing_only=True):
                        motif = f"aucun mur contreventant porteur à l'étage {below}"
                        break
                if not motif:
                    for above in order[i + 1 :]:
                        if paroi_above(wall_name, above) and not covering(wall_name, above):
                            motif = f"ouverture au-dessus à l'étage {above}"
                            break
                # Le cisaillement descend dans tous les murs contreventants recouverts (au prorata), même si le
                # recouvrement est insuffisant pour la continuité : sans continuité imposée, le mur reste actif.
                below_walls = (
                    overlapping(wall_name, order[i - 1], bracing_only=True) or overlapping(wall_name, order[i - 1])
                    if i > 0
                    else []
                )
                total = sum(o for _, o, _ in below_walls)
                self._wall_transfers[wall_name] = [(w, o / total, sg) for w, o, sg in below_walls] if total else []
                # Appuis verticaux bruts (charges G, vent ascendant), indépendants du statut contreventant.
                supports = overlapping(wall_name, order[i - 1]) if i > 0 else []
                total_s = sum(o for _, o, _ in supports)
                self._wall_supports[wall_name] = [(w, o / total_s, sg) for w, o, sg in supports] if total_s else []
                self.data_continuity.loc[wall_name] = [
                    etage,
                    not motif,
                    motif,
                    ", ".join(w for w, _, _ in below_walls) or ("fondations" if i == 0 else ""),
                ]
        # Les efforts ne descendent que dans des murs contreventants (continus jusqu'aux fondations).
        continuous = set(self.data_continuity.index[self.data_continuity["Continu"].astype(bool)])
        for wall_name, transfers in self._wall_transfers.items() if self.continuite_verticale else ():
            kept = [(w, r, sg) for w, r, sg in transfers if w in continuous]
            total = sum(r for _, r, _ in kept)
            self._wall_transfers[wall_name] = [(w, r / total, sg) for w, r, sg in kept] if total else []
        for wall_name, row in self.data_continuity.iterrows():
            if not row["Continu"]:
                logger.warning("MOB : mur %s non contreventant (%s).", wall_name, row["Motif"])
        return self.data_continuity

    def _apply_vertical_continuity(self):
        """Annule la raideur des murs discontinus et recentre les systèmes sur les murs conservés."""
        self.vertical_continuity(getattr(self, "_floors_order", None))
        excluded = set(self.data_continuity.index[~self.data_continuity["Continu"].astype(bool)])
        for sys in self.data.values():
            for sys_name, sys_wall in sys.items():
                names = list(sys_wall["Murs"])
                if not excluded.intersection(names):
                    continue
                geo = self._sys_wall_geometry(sys_name, sys_wall)
                for wall_name in excluded.intersection(names):
                    self.data_Kser_walls.loc[wall_name, "Kser mur"] = 0 * self.data_Kser_walls.loc[wall_name, "Kser mur"]
                    self.data_Kser_walls.loc[wall_name, "Coeff. équivalence"] = 0
                kept = [w for w in names if w not in excluded]
                self.data_Kser_sys_walls.loc[sys_name, "Kser système de mur"] = sum(
                    (self.data_Kser_walls.loc[w, "Kser mur"] for w in kept), 0
                )
                self.data_Kser_sys_walls.loc[sys_name, "Coeff. équivalence"] = sum(
                    (self.data_Kser_walls.loc[w, "Coeff. équivalence"] for w in kept), 0
                )
                weights = [self._val(self.data_Kser_walls.loc[w, "Kser mur"]) for w in kept]
                if sum(weights) > 0:
                    mids = [
                        ((geo["walls"][w][0][0] + geo["walls"][w][1][0]) / 2,
                         (geo["walls"][w][0][1] + geo["walls"][w][1][1]) / 2)
                        for w in kept
                    ]
                    self._eff_centers[sys_name] = (
                        float(np.average([m[0] for m in mids], weights=weights)),
                        float(np.average([m[1] for m in mids], weights=weights)),
                    )

    def distribute_wind_loads(self, resultants: list, floors: list | None = None) -> dict:
        """Répartit des résultantes de vent horizontales (par zone) sur les planchers.

        Chaque résultante d'altitude ZFw est partagée entre les deux niveaux qui l'encadrent par la règle
        du levier (façade portant entre planchers comme une poutre sur deux appuis) : pour une pression
        uniforme, la moitié basse du RDC est reprise directement par les fondations. Au-dessus du dernier
        plancher (toiture), la résultante revient au dernier plancher. Le plancher haut de l'étage i
        est porté par les murs de l'étage i.

        Niveaux : altitude de base des parois (z_base) + hauteur d'étage, sinon hauteurs d'étage cumulées.
        Toutes les altitudes, ZFw compris, sont mesurées depuis les fondations (base de l'étage le plus bas).

        Args:
            resultants (list): [{"Fw_Ed_ELS": kN, "Fw_Ed_ELU": kN, "XFw": m, "YFw": m, "ZFw": m}, ...].
            floors (list, optional): Étages du bas vers le haut (voir calculate_building_loads).

        Returns:
            dict: {etage: {"Fw_Ed_ELS", "Fw_Ed_ELU", "XFw", "YFw"}} pour calculate_building_loads.
                Le détail par niveau (fondations incluses) est dans data_wind_levels.
        """
        order = self._floors_bottom_up(floors)
        if not order:
            raise ValueError("Aucun étage MOB pour répartir les efforts de vent.")
        heights = {e: max(self._val(s["Hauteur étage"]) for s in self.data[e].values()) for e in order}
        bases = {}
        for e in order:
            z = [self._val(s["Altitude"]) for s in self.data[e].values() if s.get("Altitude") is not None]
            if z:
                bases[e] = min(z)
        if len(bases) != len(order):
            z, bases = 0.0, {}
            for e in order:
                bases[e] = z
                z += heights[e]
        # Altitudes relatives aux fondations (base de l'étage le plus bas), comme ZFw.
        z_f = bases[order[0]]
        levels = [("Fondations", 0.0)] + [(e, bases[e] - z_f + heights[e]) for e in order]
        acc = {name: [0.0, 0.0, 0.0, 0.0] for name, _ in levels}  # ELS, ELU, ΣF·X, ΣF·Y

        def add(name, share, r):
            F_ELS, F_ELU = float(r.get("Fw_Ed_ELS") or 0) * share, float(r.get("Fw_Ed_ELU") or 0) * share
            w = F_ELU or F_ELS
            a = acc[name]
            a[0] += F_ELS
            a[1] += F_ELU
            a[2] += w * float(r.get("XFw") or 0)
            a[3] += w * float(r.get("YFw") or 0)

        for r in resultants:
            z = float(r.get("ZFw") or 0)
            if z >= levels[-1][1]:
                add(levels[-1][0], 1.0, r)
                continue
            if z <= levels[0][1]:
                add(levels[0][0], 1.0, r)
                continue
            for (n0, z0), (n1, z1) in zip(levels, levels[1:]):
                if z0 <= z < z1:
                    up = (z - z0) / (z1 - z0)
                    add(n0, 1 - up, r)
                    add(n1, up, r)
                    break

        self.data_wind_levels = pd.DataFrame(columns=["z niveau", "Fw,Ed ELS", "Fw,Ed ELU", "XFw", "YFw"], dtype=object)
        self.data_wind_levels.index.name = "Niveau"
        efforts = {}
        for name, z in levels:
            F_ELS, F_ELU, mx, my = acc[name]
            w = F_ELU or F_ELS
            X, Y = (mx / w, my / w) if w else (0.0, 0.0)
            self.data_wind_levels.loc[name] = [
                round(z, 3) * si.m, F_ELS * si.kN, F_ELU * si.kN, round(X, 3) * si.m, round(Y, 3) * si.m
            ]
            if name != "Fondations" and (F_ELS or F_ELU):
                efforts[name] = {"Fw_Ed_ELS": F_ELS, "Fw_Ed_ELU": F_ELU, "XFw": X, "YFw": Y}
        return efforts

    def distribute_roof_uplift(
        self, Fw_up_Ed: si.kN, XFw_up: si.m = 0, YFw_up: si.m = 0, etage: str | None = None
    ) -> "pd.DataFrame":
        """Répartit l'effort de vent vertical ascendant de toiture (Fw↕, ELU) sur les murs du dernier étage.

        Répartition en plaque rigide : charge linéique w = a + b·(x − x̄) + c·(y − ȳ) sur les murs en plan,
        dont la résultante vaut Fw_up_Ed et passe par (XFw_up, YFw_up). Une valeur négative (charge
        descendante) est ramenée à 0, ce qui va dans le sens de la sécurité.

        Args:
            Fw_up_Ed (float): Effort de vent vertical ascendant de calcul (ELU) en kN.
            XFw_up (float): Abscisse du point d'application en m. Defaults to 0.
            YFw_up (float): Ordonnée du point d'application en m. Defaults to 0.
            etage (str, optional): Étage portant la toiture. Defaults to l'étage le plus haut.

        Returns:
            pd.DataFrame: data_roof_uplift indexé par mur, colonnes ["Étage", "w,up,Ed", "Δw,up,Ed"] (kN/m) :
                charge moyenne et écart entre extrémités. L'ancrage le plus chargé reprend
                l·(w/2 + Δw/12) (réaction d'une charge trapézoïdale).
        """
        if not hasattr(self, "data_Kser_walls"):
            self.get_Kser_wall()
        order = self._floors_bottom_up(getattr(self, "_floors_order", None))
        etage = etage or order[-1]
        walls, _ = self._plan_walls()
        segs = {w: (p0, p1) for w, (e, _a, p0, p1, _s) in walls.items() if e == etage}
        self.data_roof_uplift = pd.DataFrame(columns=["Étage", "w,up,Ed", "Δw,up,Ed"], dtype=object)
        self.data_roof_uplift.index.name = "Mur"
        L = {w: ((p1[0] - p0[0]) ** 2 + (p1[1] - p0[1]) ** 2) ** 0.5 for w, (p0, p1) in segs.items()}
        total = sum(L.values())
        if not segs or not total or not Fw_up_Ed:
            return self.data_roof_uplift
        mid = {w: ((p0[0] + p1[0]) / 2, (p0[1] + p1[1]) / 2) for w, (p0, p1) in segs.items()}
        xb = sum(L[w] * mid[w][0] for w in segs) / total
        yb = sum(L[w] * mid[w][1] for w in segs) / total
        Ixx = Iyy = Ixy = 0.0
        for w, (p0, p1) in segs.items():
            dx, dy = p1[0] - p0[0], p1[1] - p0[1]
            ex, ey = mid[w][0] - xb, mid[w][1] - yb
            Ixx += L[w] * (ex**2 + dx**2 / 12)
            Iyy += L[w] * (ey**2 + dy**2 / 12)
            Ixy += L[w] * (ex * ey + dx * dy / 12)
        F = float(Fw_up_Ed)
        b, c = np.linalg.pinv(np.array([[Ixx, Ixy], [Ixy, Iyy]])) @ np.array([F * (XFw_up - xb), F * (YFw_up - yb)])
        a = F / total
        for w, (p0, p1) in segs.items():
            # Valeurs aux extrémités du mur (charge linéaire le long du mur), ramenées à 0 si descendantes.
            w0 = max(float(a + b * (p0[0] - xb) + c * (p0[1] - yb)), 0.0)
            w1 = max(float(a + b * (p1[0] - xb) + c * (p1[1] - yb)), 0.0)
            self.data_roof_uplift.loc[w] = [etage, (w0 + w1) / 2 * si.kN / si.m, abs(w1 - w0) * si.kN / si.m]
        return self.data_roof_uplift

    def calculate_building_loads(
        self,
        efforts: dict | list,
        alpha_Fw: float = 0,
        e_acc: si.m = 0,
        floors: list | None = None,
        continuite_verticale: bool = True,
        Fw_up_Ed: si.kN = 0,
        XFw_up: si.m = 0,
        YFw_up: si.m = 0,
    ) -> "pd.DataFrame":
        """Calcule les efforts de tous les étages avec descente des charges jusqu'aux fondations.

        Les étages sont traités du haut vers le bas. À chaque étage, l'effort horizontal propre au niveau
        (efforts[etage]) est réparti par calculate_loads_and_deformations entre les murs contreventants,
        puis chaque mur reçoit le cisaillement et le soulèvement des murs qu'il porte (vertical_continuity) :

        - Fv,Ed = Fv,Ed,propre + Σ ratio · Fv,Ed,sup (ratio = part de recouvrement) ;
        - Ft,Ed = max(Ft,brut - GAMMA_G_INF · g_k · l / 2, 0), Ft,brut = |Fv,Ed| · h / l + Σ Ft,brut,sup
          (soulèvement brut transmis, car g_k est la charge permanente cumulée au niveau du mur).

        Avec continuite_verticale, les murs non continus sur toute la hauteur (ouverture à un étage,
        absence de mur porteur) ne sont pas contreventants. La charge g_k_lin de chaque mur doit inclure
        les charges permanentes descendant des étages supérieurs.

        Args:
            efforts (dict | list): {etage: {"Fw_Ed_ELS": kN, "Fw_Ed_ELU": kN, "XFw": m, "YFw": m}}, effort
                horizontal appliqué au niveau de chaque étage (non cumulé), un étage absent ne recevant que les
                efforts des étages supérieurs ; ou liste de résultantes par zone avec leur altitude "ZFw" (m),
                réparties sur les planchers par distribute_wind_loads.
            alpha_Fw (float): Angle des efforts en degrés (sens trigonométrique). Defaults to 0.
            e_acc (float): Excentricité accidentelle en m (voir calculate_loads_and_deformations). L'enveloppe
                étant retenue à chaque étage, les efforts propres et transmis sont cumulés en valeur absolue.
                Defaults to 0.
            floors (list, optional): Étages du bas vers le haut. Par défaut RDC, R+1… ou l'ordre de saisie.
            continuite_verticale (bool): Exclut les murs discontinus sur la hauteur. Defaults to True.
            Fw_up_Ed (float): Vent vertical ascendant de toiture Fw↕ de calcul (ELU) en kN, réparti sur les
                murs du dernier étage par distribute_roof_uplift puis descendu de mur en mur jusqu'aux
                fondations (charge linéique ascendante w, Ft,Ed += w·l/2). Defaults to 0.
            XFw_up (float): Abscisse du point d'application de Fw↕ en m. Defaults to 0.
            YFw_up (float): Ordonnée du point d'application de Fw↕ en m. Defaults to 0.

        Returns:
            pd.DataFrame: data_walls_loads, avec les efforts cumulés de chaque mur.
        """
        if isinstance(efforts, (list, tuple)):
            efforts = self.distribute_wind_loads(list(efforts), floors)
        self.continuite_verticale = continuite_verticale
        self._floors_order = floors
        order = self._floors_bottom_up(floors)
        Ks = self.get_Kser_wall()
        if not hasattr(self, "data_continuity") or not continuite_verticale:
            self.vertical_continuity(floors)
        self._init_loads_frames()
        tr_ELU, tr_ELS, tr_Ft, tr_w, tr_g = {}, {}, {}, {}, {}
        self.data_g_k_walls = pd.DataFrame(columns=["Étage", "g,k tête", "g,k cumulée"], dtype=object)
        self.data_g_k_walls.index.name = "Mur"
        if Fw_up_Ed:
            for wall_name, row in self.distribute_roof_uplift(Fw_up_Ed, XFw_up, YFw_up, order[-1]).iterrows():
                # Charge uniforme équivalente à la réaction de l'extrémité la plus chargée : w + Δw/6.
                tr_w[wall_name] = self._val(row["w,up,Ed"]) + self._val(row["Δw,up,Ed"]) / 6  # N/m
        elif hasattr(self, "data_roof_uplift"):
            del self.data_roof_uplift
        for etage in reversed(order):
            eff = dict(efforts.get(etage) or {})
            if eff.get("Fw_Ed_ELS"):
                self.calculate_loads_and_deformations(etage=etage, alpha_Fw=alpha_Fw, e_acc=e_acc, **eff)
            for sys_name, sys_wall in self.data[etage].items():
                K_sys = self._val(Ks.loc[sys_name, "Kser système de mur"])
                if eff.get("Fw_Ed_ELS") and sys_name in self.data_sys_walls_loads.index:
                    delta_own = self._val(self.data_sys_walls_loads.loc[sys_name, "delta,v,Ed,i ELS"])
                else:
                    delta_own = 0.0
                delta_own = 0.0 if np.isnan(delta_own) else delta_own
                F_sys, F_ELS_tr_sys = 0 * si.N, 0.0
                for wall_name, wall in sys_wall["Murs"].items():
                    Kw = self.data_Kser_walls.loc[wall_name, "Kser mur"]
                    Kw_SI = self._val(Kw)
                    own = self.data_walls_loads.loc[wall_name, "Fv,Ed,i ELU"] if eff.get("Fw_Ed_ELS") else None
                    own = 0 * si.N if own is None or np.isnan(self._val(own)) else own
                    tr = tr_ELU.get(wall_name, 0)
                    F_ELS = delta_own * Kw_SI + tr_ELS.get(wall_name, 0.0)
                    if e_acc:
                        # Enveloppe ±e_acc retenue séparément à chaque étage : les pics de signes
                        # opposés ne doivent pas se compenser, on cumule les valeurs absolues.
                        sgn = 1 if (self._val(own) or tr) >= 0 else -1
                        Fv = sgn * (abs(self._val(own)) + abs(tr)) * si.N
                        own_ELS = delta_own * Kw_SI
                        sgn_ELS = 1 if (own_ELS or tr_ELS.get(wall_name, 0.0)) >= 0 else -1
                        F_ELS = sgn_ELS * (abs(own_ELS) + abs(tr_ELS.get(wall_name, 0.0)))
                    else:
                        Fv = own + tr * si.N
                    F_ELS_tr_sys += tr_ELS.get(wall_name, 0.0)
                    h = sys_wall["Hauteur du système de mur"]
                    # Soulèvement brut transmis vers le bas ; la charge G stabilisante est cumulée
                    # (tête du mur + charges descendues des murs supérieurs) et retranchée une
                    # seule fois à chaque niveau.
                    Ft_brut = abs(Fv) * h / wall["Longueur"] + tr_Ft.get(wall_name, 0) * si.N
                    Ft = Ft_brut
                    g_head = self._val(wall.get("Charge linéique G") or 0)  # N/m
                    g_cum = g_head + tr_g.get(wall_name, 0.0)
                    self.data_g_k_walls.loc[wall_name] = [
                        etage, g_head * si.N / si.m, g_cum * si.N / si.m
                    ]
                    if g_cum or wall.get("Charge linéique vent ascendante"):
                        Ft = Ft - self._vertical_line_relief(wall, g_cum * si.N / si.m)
                    w_up = tr_w.get(wall_name, 0.0)  # vent ascendant de toiture transmis, N/m
                    if w_up:
                        Ft = Ft + w_up * wall["Longueur"] / 2 * si.N / si.m
                    Ft = Ft if self._val(Ft) > 0 else 0 * si.N
                    self.data_walls_loads.loc[wall_name] = [etage, Fv, Ft]
                    for panel_name, panel in wall["Panneaux"].items():
                        if not panel["Contreventement"]:
                            continue
                        Kp = self.data_Kser_panels.loc[panel_name, "Kser,p unit."]
                        self.data_panels_loads.loc[panel_name] = [
                            etage,
                            self._distribute_force_by_stiffness(Fv, Kp, Kw),
                        ]
                    F_sys = F_sys + Fv
                    for below, ratio, sign in self._wall_transfers.get(wall_name, []):
                        tr_ELU[below] = tr_ELU.get(below, 0) + sign * ratio * self._val(Fv)
                        tr_ELS[below] = tr_ELS.get(below, 0.0) + sign * ratio * F_ELS
                        tr_Ft[below] = tr_Ft.get(below, 0) + self._val(Ft_brut)
                    if g_cum:
                        for below, ratio, _sign in self._wall_supports.get(wall_name, []):
                            l_below = self._val(self.data_walls[below]["Longueur"])
                            tr_g[below] = tr_g.get(below, 0.0) + g_cum * self._val(wall["Longueur"]) * ratio / l_below
                    if w_up:
                        supports = self._wall_supports.get(wall_name, [])
                        for below, ratio, _sign in supports:
                            l_below = self._val(self.data_walls[below]["Longueur"])
                            tr_w[below] = tr_w.get(below, 0.0) + w_up * self._val(wall["Longueur"]) * ratio / l_below
                        if not supports and etage != order[0]:
                            logger.warning(
                                "MOB : vent ascendant du mur %s non descendu (aucun mur inférieur aligné), "
                                "vérifier son cheminement jusqu'aux fondations.",
                                wall_name,
                            )
                delta = delta_own + (F_ELS_tr_sys / K_sys if K_sys else 0.0)
                self.data_sys_walls_loads.loc[sys_name] = [etage, delta * si.m if K_sys else np.nan, F_sys]
        return self.data_walls_loads

    def synthese_torsion(self) -> "pd.DataFrame":
        """Retourne la synthèse de torsion par étage (après calculate_loads_and_deformations).

        Colonnes : centre de raideur (xO, yO), excentricités de la force (ex, ey), raideurs de translation
        globales (Kx, Ky), raideur de torsion au centre de raideur (K_theta), rayons de torsion
        (r_x = sqrt(K_theta/Ky), r_y = sqrt(K_theta/Kx), cf. EN 1998-1 §4.2.3.2) et rotation ELS du diaphragme,
        calculés avec les raideurs ELS (Kser). xO ELU, yO ELU : centre de raideur avec Ku = 2/3 Kser pour
        les MOB (différent du CR ELS uniquement en présence de murs béton).

        Returns:
            pd.DataFrame: Tableau data_torsion indexé par étage.
        """
        if getattr(self, "data_torsion", None) is None:
            raise ValueError("Lancer calculate_loads_and_deformations avant synthese_torsion.")
        return self.data_torsion

    # ------------------------------------------------------------------
    # Murs béton (refends)
    # ------------------------------------------------------------------

    @property
    def data_concrete_walls(self) -> dict:
        """Retourne le dictionnaire des murs béton (refends) participant au contreventement."""
        if not hasattr(self, "_data_concrete"):
            self._data_concrete = {}
        return self._data_concrete

    def add_concrete_wall(
        self,
        l_wall: si.m,
        t_wall: si.m,
        h_wall: si.m,
        X: si.m = 0,
        Y: si.m = 0,
        alpha_w: float = 0,
        etage: str = Batiment.ETAGE,
        classe_beton: str = "C25/30",
        Ecm: si.MPa = None,
        coeff_fissuration: float = 0.5,
        nu: float = 0.2,
        K_override: si.kN / si.mm = None,
    ) -> str:
        """Ajoute un mur béton (refend, voile) participant au contreventement de l'étage.

        Les murs béton sont nommés automatiquement B1, B2, … Seule la raideur dans le plan du mur
        est prise en compte (raideurs hors plan et de torsion propre négligées).
        Par défaut la raideur est celle d'une console encastrée en pied (flexion + cisaillement) :

            K = 1 / (h³ / (3·E·I) + 1,2·h / (G·A)),  I = t·l³/12,  A = t·l,  G = E / (2(1+ν)),
            E = coeff_fissuration · Ecm

        Pour un voile tenu en tête par un plancher rigide sur plusieurs niveaux ou un voile percé,
        renseigner K_override (raideur issue d'un modèle dédié).

        Args:
            l_wall (float): Longueur du mur dans son plan en m.
            t_wall (float): Épaisseur du mur en m.
            h_wall (float): Hauteur du mur (de l'encastrement au diaphragme) en m.
            X (float): Coordonnée X du milieu du mur depuis l'origine du repère du calculateur, en m.
            Y (float): Coordonnée Y du milieu du mur depuis l'origine du repère du calculateur, en m.
            alpha_w (float): Orientation du mur dans le sens trigonométrique, en degrés. Defaults to 0.
            etage (str): Nom de l'étage auquel appartient le mur. Defaults to premier étage.
            classe_beton (str): Classe de résistance du béton (ex. "C25/30"), utilisée pour Ecm.
            Ecm (float, optional): Module sécant du béton en MPa. Écrase la valeur de la classe. Defaults to None.
            coeff_fissuration (float): Coefficient de réduction de raideur pour fissuration
                (0,5 usuel, EN 1998-1 §4.3.1(7) ; 1,0 si béton non fissuré). Defaults to 0.5.
            nu (float): Coefficient de Poisson du béton. Defaults to 0.2.
            K_override (float, optional): Raideur dans le plan en kN/mm. Si fournie, remplace le calcul.

        Returns:
            str: Nom attribué au mur béton (ex. : "B1").
        """
        etage = etage[0] if isinstance(etage, (tuple, list)) else etage
        if Ecm is None:
            Ecm = float(self._data_from_csv("caracteristique_meca_beton.csv").loc[classe_beton, "Ecm"])
        if K_override:
            K = K_override * 1e6
        else:
            if l_wall <= 0 or t_wall <= 0 or h_wall <= 0:
                raise ValueError("l_wall, t_wall et h_wall doivent être strictement positifs.")
            E = coeff_fissuration * Ecm * 1e6
            G = E / (2 * (1 + nu))
            I = t_wall * l_wall**3 / 12
            A = t_wall * l_wall
            K = 1 / (h_wall**3 / (3 * E * I) + 1.2 * h_wall / (G * A))

        name = f"B{len(self.data_concrete_walls) + 1}"
        self.data_concrete_walls[name] = {
            "Etage": etage,
            "Longueur": l_wall * si.m,
            "Epaisseur": t_wall * si.m,
            "Hauteur": h_wall * si.m,
            "X": X * si.m,
            "Y": Y * si.m,
            "alpha": alpha_w,
            "Classe béton": classe_beton,
            "Ecm": Ecm * si.MPa,
            "Coeff. fissuration": coeff_fissuration,
            "Kser": K * si.N / si.m,
        }
        return name

    # ------------------------------------------------------------------
    # Visualisation
    # ------------------------------------------------------------------

    def _sys_wall_geometry(self, sys_name: str, sys_wall: dict) -> dict:
        """Calcule la géométrie globale d'un système de mur (origine, direction, murs).

        L'origine locale (coin gauche) est déduite de (Xg, Yg), considéré comme le centre de raideur
        du système : x_c,local = Σ(Kw · (position + L/2)) / ΣKw (pondération par les longueurs à défaut).
        """
        alpha = radians(sys_wall.get("alpha_sw", 0))
        ux, uy = cos(alpha), sin(alpha)
        weights, centers, segments = [], [], {}
        Kw_df = getattr(self, "data_Kser_walls", None)
        Kw_raw = getattr(self, "_Kser_walls_raw", None)
        for wall_name, wall in sys_wall["Murs"].items():
            x0 = self._val(wall["Position en X"])
            L = self._val(wall["Longueur"])
            segments[wall_name] = (x0, x0 + L)
            if Kw_raw is not None and wall_name in Kw_raw.index:
                Kw = Kw_raw[wall_name]
            else:
                Kw = Kw_df.loc[wall_name, "Kser mur"] if Kw_df is not None and wall_name in Kw_df.index else 0
            weights.append(self._val(Kw))
            centers.append(x0 + L / 2)
        if not weights or sum(weights) <= 0:
            weights = [b - a for a, b in segments.values()]
        xc = float(np.average(centers, weights=weights)) if centers and sum(weights) > 0 else 0
        Xg, Yg = self._val(sys_wall.get("Xg", 0)), self._val(sys_wall.get("Yg", 0))
        ox, oy = Xg - xc * ux, Yg - xc * uy
        if sys_wall.get("X origine") is not None and sys_wall.get("Y origine") is not None:
            # Origine exportée par Cadwork : Xg y est pondéré par les largeurs de panneaux,
            # le recentrage par les raideurs décalerait les murs en plan.
            ox, oy = self._val(sys_wall["X origine"]), self._val(sys_wall["Y origine"])

        def to_global(t):
            return ox + t * ux, oy + t * uy

        return {
            "origin": (ox, oy),
            "dir": (ux, uy),
            "center": (Xg, Yg),
            "length": self._val(sys_wall["Longueur du système de mur"]),
            "walls": {name: (to_global(a), to_global(b)) for name, (a, b) in segments.items()},
            "to_global": to_global,
        }

    def show_plan(
        self,
        etage: str = None,
        show_forces: bool = True,
        show_labels: bool = True,
        ax=None,
        filepath: str = None,
        show: bool = True,
    ):
        """Affiche la vue en plan du contreventement d'un étage (matplotlib).

        Représente les systèmes de mur MOB (murs pleins en trait épais, ouvertures en pointillés),
        les murs béton (hachurés), le centre de raideur / torsion (CR), la force résultante appliquée
        et son excentricité, ainsi que les efforts ELU repris par chaque élément (flèches dans leur plan).
        Si taux_walls a été appelé, les murs MOB sont colorés selon leur taux de cisaillement
        (vert < 70 %, orange < 100 %, rouge ≥ 100 %).

        Args:
            etage (str, optional): Étage à représenter. Defaults to dernier étage calculé, sinon premier étage.
            show_forces (bool): Affiche la force appliquée et les efforts repris. Defaults to True.
            show_labels (bool): Affiche les noms et valeurs. Defaults to True.
            ax (matplotlib.axes.Axes, optional): Axe existant sur lequel tracer. Defaults to None.
            filepath (str, optional): Chemin d'export de l'image (PNG, PDF, SVG…). Defaults to None.
            show (bool): Appelle plt.show(). Defaults to True.

        Returns:
            tuple: (fig, ax) matplotlib.
        """
        import matplotlib.pyplot as plt
        from matplotlib.patches import Polygon

        last = getattr(self, "_last_load", None)
        if etage is None and last:
            etage = last["Etage"]
        etage = self._resolve_etage(etage)
        if etage is None:
            raise ValueError("Aucun mur à représenter.")
        if getattr(self, "data_Kser_walls", None) is None and self.data:
            self.get_Kser_wall()

        fig, ax = plt.subplots(figsize=(10, 8)) if ax is None else (ax.figure, ax)
        taux = getattr(self, "taux_FvRd_walls", None)
        sys_loads = getattr(self, "data_sys_walls_loads", None)
        concrete_loads = getattr(self, "data_concrete_loads", None)
        loaded = bool(show_forces and last and last["Etage"] == etage)

        def color_taux(t):
            return "tab:green" if t < 70 else ("tab:orange" if t < 100 else "tab:red")

        def load_of(df, name):
            if df is None or name not in df.index or df.loc[name, "Étage"] != etage:
                return None
            F = df.loc[name, "Fv,Ed,i ELU"]
            return None if F is None or (isinstance(F, float) and np.isnan(F)) else self._val(F)

        points, arrows = [], []
        for sys_name, sys_wall in self.data.get(etage, {}).items():
            geo = self._sys_wall_geometry(sys_name, sys_wall)
            p0, p1 = geo["to_global"](0), geo["to_global"](geo["length"])
            points += [p0, p1]
            ax.plot([p0[0], p1[0]], [p0[1], p1[1]], ls=":", color="grey", lw=1.5, zorder=1)
            for wall_name, (a, b) in geo["walls"].items():
                color = "saddlebrown"
                if taux is not None and wall_name in taux.index:
                    color = color_taux(abs(taux.loc[wall_name, "Taux cisaillement (%)"]))
                ax.plot([a[0], b[0]], [a[1], b[1]], color=color, lw=6, solid_capstyle="butt", zorder=2)
                if show_labels:
                    ax.annotate(
                        wall_name,
                        ((a[0] + b[0]) / 2, (a[1] + b[1]) / 2),
                        xytext=(0, -12),
                        textcoords="offset points",
                        ha="center",
                        fontsize=7,
                        color=color,
                    )
            ax.plot(*geo["center"], marker="o", ms=4, color="saddlebrown", zorder=3)
            if show_labels:
                ax.annotate(
                    sys_name, geo["center"], xytext=(4, 6), textcoords="offset points", fontsize=9, weight="bold"
                )
            F = load_of(sys_loads, sys_name) if loaded else None
            if F is not None:
                arrows.append((geo["center"], geo["dir"], F))

        for name, wall in self.data_concrete_walls.items():
            if wall["Etage"] != etage:
                continue
            al = radians(wall["alpha"])
            ux, uy, nx, ny = cos(al), sin(al), -sin(al), cos(al)
            X, Y = self._val(wall["X"]), self._val(wall["Y"])
            L, t = self._val(wall["Longueur"]) / 2, self._val(wall["Epaisseur"]) / 2
            corners = [
                (X + i * L * ux + j * t * nx, Y + i * L * uy + j * t * ny)
                for i, j in ((-1, -1), (1, -1), (1, 1), (-1, 1))
            ]
            points += corners
            ax.add_patch(
                Polygon(corners, closed=True, facecolor="lightgrey", edgecolor="dimgrey", hatch="///", zorder=2)
            )
            if show_labels:
                ax.annotate(
                    name, (X, Y), xytext=(4, 6), textcoords="offset points", fontsize=9, weight="bold", color="dimgrey"
                )
            F = load_of(concrete_loads, name) if loaded else None
            if F is not None:
                arrows.append(((X, Y), (ux, uy), F))

        torsion = getattr(self, "data_torsion", None)
        cr = cr_ELU = None
        if torsion is not None and etage in torsion.index:
            cr = (self._val(torsion.loc[etage, "xO"]), self._val(torsion.loc[etage, "yO"]))
            cr_ELU = (self._val(torsion.loc[etage, "xO ELU"]), self._val(torsion.loc[etage, "yO ELU"]))
            if np.hypot(cr_ELU[0] - cr[0], cr_ELU[1] - cr[1]) < 0.01:
                cr_ELU = None
            points += [p for p in (cr, cr_ELU) if p]

        if loaded:
            points.append((last["XFw"], last["YFw"]))
        pts = np.array(points) if points else np.zeros((1, 2))
        extent = max(np.ptp(pts[:, 0]), np.ptp(pts[:, 1]), 1.0)

        if arrows:
            F_max = max(abs(F) for *_, F in arrows) or 1
            for (x, y), (ux, uy), F in arrows:
                k = 0.15 * extent * F / F_max
                ax.annotate(
                    "",
                    xy=(x + k * ux, y + k * uy),
                    xytext=(x, y),
                    arrowprops=dict(arrowstyle="->", color="tab:blue", lw=1.5),
                    zorder=4,
                )
                if show_labels:
                    ax.annotate(
                        f"{F / 1e3:.1f} kN",
                        (x + k * ux, y + k * uy),
                        xytext=(3, 3),
                        textcoords="offset points",
                        fontsize=7,
                        color="tab:blue",
                    )

        if cr is not None:
            ax.plot(*cr, marker="X", ms=12, color="tab:purple", zorder=5, label="Centre de raideur / torsion")
            if show_labels:
                ax.annotate("CR", cr, xytext=(6, -12), textcoords="offset points", color="tab:purple", weight="bold")
        if cr_ELU is not None:
            ax.plot(*cr_ELU, marker="x", ms=9, color="tab:pink", zorder=5, label="Centre de raideur ELU (Ku)")

        if loaded:
            XF, YF, a = last["XFw"], last["YFw"], radians(last["alpha_Fw"])
            L = 0.25 * extent
            ax.annotate(
                "",
                xy=(XF + L * cos(a), YF + L * sin(a)),
                xytext=(XF, YF),
                arrowprops=dict(arrowstyle="-|>", color="tab:red", lw=2.5, mutation_scale=20),
                zorder=6,
            )
            ax.plot(XF, YF, marker="o", color="tab:red", zorder=6, label="Force résultante Fw")
            if show_labels:
                ax.annotate(
                    f"Fw,ELU = {last['Fw_Ed_ELU']:.1f} kN\nFw,ELS = {last['Fw_Ed_ELS']:.1f} kN",
                    (XF + L * cos(a), YF + L * sin(a)),
                    xytext=(5, 5),
                    textcoords="offset points",
                    color="tab:red",
                    fontsize=8,
                )
            if cr is not None:
                ax.plot([cr[0], XF], [cr[1], YF], ls="--", color="tab:purple", lw=1, zorder=4, label="Excentricité")

        ax.set_aspect("equal", adjustable="datalim")
        ax.grid(True, ls=":", alpha=0.6)
        ax.set_xlabel("X (m)")
        ax.set_ylabel("Y (m)")
        ax.set_title(f"Contreventement - {etage}")
        if ax.get_legend_handles_labels()[0]:
            ax.legend(loc="best", fontsize=8)
        if filepath:
            fig.savefig(filepath, dpi=150, bbox_inches="tight")
        if show:
            plt.show()
        return fig, ax

    @property
    def data(self):
        return self._data_MOB

    @data.setter
    def data(self, data: dict):
        self._data_MOB = data

    @property
    def data_sys_walls(self) -> dict:
        """Retourne un dictionnaire des systèmes de mur sans leur sous-clé 'Murs'.

        Returns:
            dict: Clés = noms des systèmes de mur, valeurs = dict de leurs propriétés
                (étage, hauteurs, longueur, position, efforts éventuels).
        """
        sys_wall_data = {}
        _data = deepcopy(self._data_MOB)
        for etage, sys in _data.items():
            for sys_name, sys_wall in sys.items():
                sys_wall.pop("Murs", None)
                sys_wall_data[sys_name] = sys_wall
        return sys_wall_data

    @property
    def data_walls(self) -> dict:
        """Retourne un dictionnaire des murs sans leur sous-clé 'Panneaux'.

        Returns:
            dict: Clés = noms des murs (ex. "S1_W1"), valeurs = dict de leurs propriétés
                (position, longueur, couturage, connecteurs).
        """
        wall_data = {}
        _data = deepcopy(self._data_MOB)
        for etage, sys in _data.items():
            for sys_name, sys_wall in sys.items():
                for wall_name, wall in sys_wall["Murs"].items():
                    wall.pop("Panneaux", None)
                    wall_data[wall_name] = wall
        return wall_data

    @property
    def data_panels(self) -> dict:
        """Retourne un dictionnaire de tous les panneaux de tous les murs et systèmes.

        Returns:
            dict: Clés = noms des panneaux (ex. "S1_W1_P1"), valeurs = dict de leurs
                propriétés (type, position, dimensions, nombre, contreventement, panneau double).
        """
        panel_data = {}
        for etage, sys in self._data_MOB.items():
            for sys_name, sys_wall in sys.items():
                for wall_name, wall in sys_wall["Murs"].items():
                    for panel_name, panel in wall["Panneaux"].items():
                        panel_data[panel_name] = panel
        return panel_data

    def add_sys_wall(
        self,
        h_etage: si.m,
        h_sys_MOB: si.m,
        l_sys_MOB: si.m,
        etage: str = Batiment.ETAGE,
        Fv_Ed_ELS: si.kN = None,
        Fv_Ed_ELU: si.kN = None,
        Xg: si.m = 0,
        Yg: si.m = 0,
        alpha_sw: float = 0,
        z_base: si.m = None,
    ) -> str:
        """Ajoute un système de mur à ossature bois (contreventement complet) au niveau d'un étage.

        Les systèmes de mur sont nommés automatiquement S1, S2, …
        Le système de mur est défini comme un repère cartésien, coin inférieur gauche
        en (0, 0), la face externe définit le sens positif des abscisses.

        Args:
            h_etage (float): Hauteur de l'étage en m.
            h_sys_MOB (float): Hauteur du système de mur en m (hauteur libre entre lisse basse et lisse haute).
            l_sys_MOB (float): Longueur totale du système de mur en m (somme des murs et des ouvertures).
            etage (str): Nom de l'étage auquel appartient le système de mur.
            Fv_Ed_ELS (float, optional): Effort de contreventement de calcul à l'ELS en kN.
                À renseigner uniquement pour écraser la valeur calculée par calculate_loads_and_deformations.
                Defaults to None.
            Fv_Ed_ELU (float, optional): Effort de contreventement de calcul à l'ELU en kN.
                À renseigner uniquement pour écraser la valeur calculée par calculate_loads_and_deformations.
                Defaults to None.
            Xg (float, optional): Coordonnée X du centre de rigidité du système de mur depuis l'origine
                du repère cartésien du calculateur, en m. Defaults to 0.
            Yg (float, optional): Coordonnée Y du centre de rigidité du système de mur depuis l'origine
                du repère cartésien du calculateur, en m. Defaults to 0.
            alpha_sw (float, optional): Angle d'orientation du système de mur dans le sens trigonométrique
                (anti-horaire) depuis l'origine, en degrés. Defaults to 0.
            z_base (float, optional): Altitude de la base du système de mur en m, utilisée pour ordonner
                les étages (calculate_building_loads). Defaults to None.

        Returns:
            str: Nom attribué au système de mur (ex. : "S1", "S2").
        """
        # Nommer les systèmes de mur de façon continue indépendamment des étages
        total_sys = sum(len(sys) for sys in self.data.values()) if self.data else 0
        name = f"S{total_sys + 1}"

        sys_wall = {
            "Etage": etage,
            "Hauteur étage": h_etage * si.m,
            "Hauteur du système de mur": h_sys_MOB * si.m,
            "Longueur du système de mur": l_sys_MOB * si.m,
            "Murs": {},
        }
        if Xg != 0 or Yg != 0 or alpha_sw != 0:
            sys_wall["Xg"] = Xg * si.m
            sys_wall["Yg"] = Yg * si.m
            sys_wall["alpha_sw"] = alpha_sw

        if z_base is not None:
            sys_wall["Altitude"] = z_base * si.m
        if Fv_Ed_ELU is not None:
            sys_wall["Fv_Ed_ELU"] = Fv_Ed_ELU * si.kN
        if Fv_Ed_ELS is not None:
            sys_wall["Fv_Ed_ELS"] = Fv_Ed_ELS * si.kN

        if self.data.get(etage) is None:
            self.data[etage] = {}
        self.data[etage][name] = sys_wall
        return name

    def add_wall_to_sys(
        self,
        sys_name: str,
        position: si.m,
        l_MOB: si.m,
        couturage_ext_rive: si.mm = 150,
        couturage_ext_inter: si.mm = 300,
        couturage_int_rive: si.mm = 0,
        couturage_int_inter: si.mm = 0,
        Ff_Rk_ext: si.N = None,
        Ff_Rk_int: si.N = None,
        Kser_ext: si.N / si.mm = None,
        Kser_int: si.N / si.mm = None,
        g_k_lin: si.kN / si.m = 0,
        w_up_lin: si.kN / si.m = 0,
    ) -> str:
        """Ajoute un mur contreventant interne à un système de mur à ossature bois.

        Les murs sont nommés automatiquement {sys_name}_W1, {sys_name}_W2, …
        Le système de mur est défini comme un repère cartésien, coin inférieur gauche
        en (0, 0), la face externe définit le sens positif des abscisses.

        Args:
            sys_name (str): Nom du système de mur auquel le mur est rattaché.
            position (float): Coordonnée X du coin gauche du mur dans le système de mur, en m.
            l_MOB (float): Longueur du mur en m (sans les ouvertures).
            couturage_ext_rive (float): Entraxe des organes en rive sur la face extérieure du panneau, en mm.
                Defaults to 150 mm.
            couturage_ext_inter (float): Entraxe des organes intermédiaires sur la face extérieure, en mm.
                Defaults to 300 mm.
            couturage_int_rive (float): Entraxe des organes en rive sur la face intérieure du panneau, en mm.
                0 si pas de panneau intérieur. Defaults to 0.
            couturage_int_inter (float): Entraxe des organes intermédiaires sur la face intérieure, en mm.
                Defaults to 0.
            Ff_Rk_ext (float, optional): Capacité résistante caractéristique de cisaillement unitaire du connecteur
                extérieur en N (valeur brute, sans Kmod ni gamma_M). Écrase la valeur issue de connecteurs_ext.
                Defaults to None.
            Ff_Rk_int (float, optional): Capacité résistante caractéristique de cisaillement unitaire du connecteur
                intérieur en N (valeur brute, sans Kmod ni gamma_M). Écrase la valeur issue de connecteurs_int.
                Defaults to None.
            Kser_ext (float, optional): Raideur ELS du connecteur extérieur en N/mm.
                Écrase la valeur issue de connecteurs_ext. Defaults to None.
            Kser_int (float, optional): Raideur ELS du connecteur intérieur en N/mm.
                Écrase la valeur issue de connecteurs_int. Defaults to None.
            g_k_lin (float, optional): Charge linéique permanente caractéristique descendant sur le mur
                (toiture, plancher, poids propre), en kN/m. Stabilisante, elle réduit l'effort de
                soulèvement : F_t,Ed = F_v,Ed·h/l − GAMMA_G_INF·g_k·l/2. Defaults to 0.
            w_up_lin (float, optional): Charge linéique ascendante de vent de calcul (ELU) sur le mur, en kN/m
                (dépression de toiture, Fw↕ réparti sur les murs porteurs). Elle s'ajoute au soulèvement :
                F_t,Ed = max(F_v,Ed·h/l + (w_up − GAMMA_G_INF·g_k)·l/2, 0). Defaults to 0.

        Returns:
            str: Nom attribué au mur (ex. : "S1_W1", "S1_W2").

        Raises:
            ValueError: Si sys_name ne correspond à aucun système de mur enregistré.
        """
        etage_found = None
        for etage, sys in self.data.items():
            if sys_name in sys.keys():
                etage_found = etage
                break
        if etage_found is None:
            raise ValueError(f"Le système de mur {sys_name} n'existe pas")

        name = f"{sys_name}_W{len(self.data[etage_found][sys_name]['Murs']) + 1}"
        wall = {"Position en X": position * si.m, "Longueur": l_MOB * si.m, "Panneaux": {}}
        if g_k_lin:
            wall["Charge linéique G"] = g_k_lin * si.kN / si.m
        if w_up_lin:
            wall["Charge linéique vent ascendante"] = w_up_lin * si.kN / si.m

        if couturage_ext_rive:
            wall["Couturage ext. rive"] = couturage_ext_rive * si.mm
            wall["Couturage ext. intermédiaire"] = couturage_ext_inter * si.mm
            if Ff_Rk_ext is None or Ff_Rk_ext == 0 * si.N:
                wall["Ff,Rk ext"] = self._data_connecteurs["Extérieur"]["Ff,Rk"]
            else:
                wall["Ff,Rk ext"] = Ff_Rk_ext * si.N
            if Kser_ext is None or Kser_ext == 0 * si.N / si.mm:
                wall["Kser ext"] = self._data_connecteurs["Extérieur"]["Kser"]
            else:
                wall["Kser ext"] = Kser_ext * si.N / si.mm

        if couturage_int_rive:
            wall["Couturage int. rive"] = couturage_int_rive * si.mm
            wall["Couturage int. intermédiaire"] = couturage_int_inter * si.mm
            if Ff_Rk_int is None or Ff_Rk_int == 0 * si.N:
                wall["Ff,Rk int"] = self._data_connecteurs["Intérieur"]["Ff,Rk"]
            else:
                wall["Ff,Rk int"] = Ff_Rk_int * si.N
            if Kser_int is None or Kser_int == 0 * si.N / si.mm:
                wall["Kser int"] = self._data_connecteurs["Intérieur"]["Kser"]
            else:
                wall["Kser int"] = Kser_int * si.N / si.mm

        self.data[etage_found][sys_name]["Murs"][name] = wall
        return name

    def add_panel_to_wall(
        self,
        wall_name: str,
        h_panel: si.mm,
        b_panel: si.mm,
        number: int = 1,
        position_panel: str = POSITION_PANEL,
        on_top_of: str = None,
        h_ref: si.mm = None,
    ) -> str:
        """Ajoute un panneau de contreventement à un mur interne.

        Les panneaux sont nommés automatiquement {wall_name}_P1, {wall_name}_P2, …
        Un panneau est automatiquement marqué non contreventant si sa largeur est inférieure
        au quart de la hauteur du mur (h/b > 4, EN 1995-1-1 §9.2.4.2) : la hauteur du mur est
        retenue même pour un panneau empilé ou recoupé au bord d'une ouverture.
        Les panneaux empilés verticalement (on_top_of) sont traités en série de raideur.

        Args:
            wall_name (str): Nom du mur auquel le panneau est rattaché.
            h_panel (float): Hauteur du panneau en mm (généralement la dimension verticale).
            b_panel (float): Largeur du panneau en mm (généralement la dimension horizontale).
            number (int): Nombre de panneaux identiques côte à côte. Defaults to 1.
            position_panel (str): Face du panneau par rapport à l'ossature.
                "Extérieur" : face extérieure du mur.
                "Intérieur" : face intérieure du mur.
            on_top_of (str, optional): Nom du panneau inférieur si ce panneau est posé
                en empilé vertical (panneaux en H/2). Defaults to None.
            h_ref (float, optional): Hauteur de mur de référence au droit du panneau en mm, pour le test
                h/b > 4 et c_i (pignon à rampant contreventant). Par défaut hauteur du système de mur.

        Returns:
            str: Nom attribué au panneau (ex. : "S1_W1_P1").

        Raises:
            ValueError: Si le système de mur parent est introuvable dans data.
        """
        sys_name = wall_name.split("_")[0]
        etage_found = None
        for etage, sys in self.data.items():
            if sys_name in sys.keys():
                etage_found = etage
                break
        if etage_found is None:
            raise ValueError(f"Le système de mur {sys_name} n'existe pas")

        name = f"{wall_name}_P{len(self.data[etage_found][sys_name]['Murs'][wall_name]['Panneaux']) + 1}"
        wall_data = self.data[etage_found][sys_name]["Murs"][wall_name]

        panel = {
            "Type": self._connecteurs[position_panel].beam_1.classe,
            "Position": position_panel,
            "Panneau double": "Non",
            "Contreventement": True,
            "Nombre": number,
            "Epaisseur": self._connecteurs[position_panel].beam_1.b,
            "Hauteur": h_panel * si.mm,
            "Largeur": b_panel * si.mm,
        }

        # EN 1995-1-1 §9.2.4.2 : un panneau de largeur b < h/4 n'est pas contreventant, h étant la hauteur
        # du mur (et non du panneau) pour les panneaux empilés ou les largeurs résiduelles recoupées au bord
        # d'une ouverture. Les bandes horizontales b > 4h (compléments de hauteur, rives) sont aussi exclues.
        h_wall = self._val(self.data[etage_found][sys_name]["Hauteur du système de mur"]) * 1e3
        if h_ref:
            h_wall = h_ref
            panel["Hauteur de référence"] = h_ref * si.mm
        if b_panel < max(h_wall, h_panel) / 4 or h_panel < b_panel / 4:
            panel["Contreventement"] = False

        if on_top_of:
            panel["On top of"] = on_top_of
            self._list_on_top_of.append(name)

        # Si le mur est composé potentiellement de deux panneaux, vérifier que les 2 côtés existent réellement
        if (
            self._connecteurs["Intérieur"]
            and self._connecteurs["Extérieur"]
            and ("Kser ext" in wall_data)
            and ("Kser int" in wall_data)
        ):
            # Si les Kser sont différents
            if wall_data["Kser ext"] != wall_data["Kser int"]:
                panel["Panneau double"] = "Panneau différent & glissement différent"
            # Si les classes sont identiques
            elif self._connecteurs["Intérieur"].beam_1.classe == self._connecteurs["Extérieur"].beam_1.classe:
                panel["Panneau double"] = "Panneau différent & glissement identique"
                # Si les largeurs sont identiques
                if self._connecteurs["Intérieur"].beam_1.b == self._connecteurs["Extérieur"].beam_1.b:
                    if (
                        ("Ff,Rk ext" in wall_data)
                        and ("Ff,Rk int" in wall_data)
                        and (wall_data["Ff,Rk ext"] == wall_data["Ff,Rk int"])
                    ):
                        panel["Panneau double"] = "Panneau et organe identiques"
            else:
                panel["Panneau double"] = "Panneau différent & glissement identique"
        self.data[etage_found][sys_name]["Murs"][wall_name]["Panneaux"][name] = panel
        return name

    def save_walls_data(self, path: str = None) -> None:
        """Sauvegarde la structure complète des murs MOB dans un fichier JSON.

        Sérialise le dictionnaire data (systèmes de mur, murs, panneaux) via le
        mécanisme Batiment.save_data. Ce fichier peut ensuite être rechargé avec load_walls_data.

        Args:
            path (str, optional): Chemin absolu du fichier de destination (.json).
                Si None, une boîte de dialogue s'ouvre pour sélectionner le fichier.
                Defaults to None.
        """
        data = {"_MOB": self.data, "_concrete": self.data_concrete_walls} if self.data_concrete_walls else self.data
        super().save_data(data, type_data="JSON", path=path)

    def load_walls_data(self, path: str = None) -> dict:
        """Charge la structure des murs MOB depuis un fichier JSON produit par save_walls_data.

        Reconstruit le dictionnaire data interne (_data_MOB) à partir du fichier JSON.

        Args:
            path (str, optional): Chemin absolu du fichier source (.json).
                Si None, une boîte de dialogue s'ouvre pour sélectionner le fichier.
                Defaults to None.

        Returns:
            dict: Dictionnaire data structuré par étage → système de mur → mur → panneau.
        """
        data = super().load_data(type_data="JSON", path=path)
        if "_concrete" in data:
            self._data_concrete = data["_concrete"]
            data = data["_MOB"]
        self.data = data
        self._list_on_top_of = [name for name, panel in self.data_panels.items() if panel.get("On top of")]
        return self.data

    def load_cadwork_data(
        self,
        path: str = None,
        couturage_ext_rive: si.mm = 150,
        couturage_ext_inter: si.mm = 300,
        couturage_int_rive: si.mm = 150,
        couturage_int_inter: si.mm = 300,
        Ff_Rk_ext: si.N = None,
        Ff_Rk_int: si.N = None,
        Kser_ext: si.N / si.mm = None,
        Kser_int: si.N / si.mm = None,
        g_k_lin: si.kN / si.m = 0,
        w_up_lin: si.kN / si.m = 0,
        g_k_lin_etages: dict | None = None,
        pignon: str = MODE_PIGNON,
    ) -> dict:
        """Importe les MOB exportés depuis Cadwork 3D et régénère add_sys_wall / add_wall_to_sys / add_panel_to_wall.

        Le fichier JSON est produit dans Cadwork par le plugin ourocode_export_mob
        (ourocode/eurocode/ec5/cadwork/ourocode_export_mob.py) à partir des « parois ossature » :
        une paroi = un système de mur, les ouvertures la découpent en murs, les panneaux de
        contreventement deviennent des panneaux (face extérieure/intérieure, panneaux empilés via on_top_of).

        Les couturages et les caractéristiques des organes ne sont pas connus dans Cadwork : ils sont
        appliqués à tous les murs importés (face intérieure uniquement si le mur possède des panneaux intérieurs).
        Le type et l'épaisseur des panneaux proviennent des connecteurs de MOB (connecteurs_ext / connecteurs_int).
        Les données importées s'ajoutent aux systèmes de mur existants ; save_walls_data permet ensuite
        de les sauvegarder au format de load_walls_data.

        Args:
            path (str, optional): Chemin du fichier JSON exporté depuis Cadwork.
                Si None, une boîte de dialogue s'ouvre. Defaults to None.
            couturage_ext_rive (float): Entraxe des organes en rive, face extérieure, en mm. Defaults to 150.
            couturage_ext_inter (float): Entraxe des organes intermédiaires, face extérieure, en mm. Defaults to 300.
            couturage_int_rive (float): Entraxe des organes en rive, face intérieure, en mm. Defaults to 150.
            couturage_int_inter (float): Entraxe des organes intermédiaires, face intérieure, en mm. Defaults to 300.
            Ff_Rk_ext (float, optional): Surcharge de Ff,Rk du connecteur extérieur en N (voir add_wall_to_sys).
            Ff_Rk_int (float, optional): Surcharge de Ff,Rk du connecteur intérieur en N (voir add_wall_to_sys).
            Kser_ext (float, optional): Surcharge de Kser du connecteur extérieur en N/mm (voir add_wall_to_sys).
            Kser_int (float, optional): Surcharge de Kser du connecteur intérieur en N/mm (voir add_wall_to_sys).
            g_k_lin (float, optional): Charge linéique permanente caractéristique stabilisante en kN/m appliquée
                aux murs importés (voir add_wall_to_sys). Une clé "g_k_lin" d'une paroi du JSON la remplace
                pour cette paroi. Defaults to 0.
            w_up_lin (float, optional): Charge linéique ascendante de vent ELU en kN/m appliquée aux murs
                importés (voir add_wall_to_sys). Une clé "w_up_lin" d'une paroi du JSON la remplace. Defaults to 0.
            g_k_lin_etages (dict, optional): Charge permanente caractéristique en tête des murs par étage,
                {etage: kN/m} (plancher ou toiture porté par les murs de l'étage, sans les étages supérieurs :
                calculate_building_loads descend et cumule les charges des murs supérieurs). Remplace g_k_lin
                pour les étages renseignés ; une clé "g_k_lin" d'une paroi du JSON reste prioritaire.
                Defaults to None.
            pignon (str): Traitement des parois pignon (triangle, trapèze, export v5), remplacé par une clé
                "pignon" de la paroi du JSON :
                "Diaphragme à l'étage" : l'effort est ramené en tête de la partie rectangulaire (hauteur à l'égout,
                min(h_left, h_right)) ; les panneaux sont recoupés à cette hauteur et la partie haute du pignon
                n'est pas contreventante (à vérifier séparément hors plan) ;
                "Rampant contreventant" : le rampant est un diaphragme ; chaque panneau est testé (h/b > 4, c_i)
                avec la hauteur de la paroi en tête du panneau, le soulèvement avec la hauteur au faîtage
                (méthode A hors de son cadre strict). Defaults to "Diaphragme à l'étage".

        Returns:
            dict: Correspondance {nom du système de mur ourocode: nom de la paroi Cadwork}.

        Raises:
            ValueError: Si le fichier n'est pas un export Cadwork ourocode, ou si des panneaux
                sont présents sur une face sans connecteur défini.
        """
        from ourocode.eurocode.ec5.cadwork.ourocode_export_mob import FORMAT, paroi_origin

        data = super().load_data(type_data="JSON", path=path)
        if data.get("format") != FORMAT:
            raise ValueError(f"Le fichier n'est pas un export Cadwork ourocode (format attendu : {FORMAT}).")
        for warning in data.get("warnings", []):
            logger.warning("Import Cadwork : %s", warning)

        mapping = {}
        for sys_data in data["sys_walls"]:
            sides = {p["position_panel"] for w in sys_data["walls"] for p in w["panels"]}
            for side in sides:
                if self._connecteurs.get(side) is None:
                    raise ValueError(
                        f"La paroi Cadwork {sys_data.get('name')} possède des panneaux côté {side} "
                        f"mais aucun connecteur {side.lower()} n'est défini dans MOB."
                    )
        for sys_data in data["sys_walls"]:
            if sys_data["h_sys_MOB"] > sys_data["h_etage"] + 0.05:
                logger.warning(
                    "Import Cadwork : paroi %s de hauteur %s m supérieure à l'étage (%s m), "
                    "vérifier la hauteur retenue pour le soulèvement (pignon, lisses).",
                    sys_data.get("name") or sys_data.get("cadwork_id"),
                    sys_data["h_sys_MOB"],
                    sys_data["h_etage"],
                )
            pignon_mode = sys_data.get("pignon") or (pignon[0] if isinstance(pignon, (tuple, list)) else pignon)
            gable = bool(sys_data.get("gable"))
            h_cut = None
            if gable and pignon_mode == self.MODE_PIGNON[0]:
                h_cut = min(
                    float(sys_data["h_sys_MOB"] if sys_data.get(k) is None else sys_data[k])
                    for k in ("h_left", "h_right")
                )
                h_cut = min(h_cut, sys_data["h_sys_MOB"])
                if h_cut < 0.05:
                    # Pignon triangulaire posé sur le diaphragme : entièrement au-dessus, non contreventant.
                    logger.warning(
                        "Import Cadwork : paroi pignon %s sans hauteur sous égout, entièrement au-dessus "
                        "du diaphragme d'étage : non contreventante (vérification hors plan à part).",
                        sys_data.get("name") or sys_data.get("cadwork_id"),
                    )
                    continue
            elif gable:
                logger.warning(
                    "Import Cadwork : paroi pignon %s en rampant contreventant, méthode A (EN 1995-1-1 §9.2.4.2) "
                    "appliquée hors de son cadre strict (panneaux non rectangulaires).",
                    sys_data.get("name") or sys_data.get("cadwork_id"),
                )
            g_k_sys = sys_data.get("g_k_lin")
            if g_k_sys is None:
                g_k_sys = (g_k_lin_etages or {}).get(sys_data["etage"], g_k_lin)
            w_up_sys = sys_data.get("w_up_lin")
            w_up_sys = w_up_lin if w_up_sys is None else w_up_sys
            sys_name = self.add_sys_wall(
                h_etage=sys_data["h_etage"],
                h_sys_MOB=h_cut or sys_data["h_sys_MOB"],
                l_sys_MOB=sys_data["l_sys_MOB"],
                etage=sys_data["etage"],
                Xg=sys_data["Xg"],
                Yg=sys_data["Yg"],
                alpha_sw=sys_data["alpha_sw"],
                z_base=sys_data.get("z_base"),
            )
            mapping[sys_name] = sys_data.get("name") or str(sys_data.get("cadwork_id"))
            # Extrémité gauche réelle de la paroi : Xg exporté est pondéré par les largeurs de panneaux,
            # le recentrer par les raideurs décalerait les murs en plan (continuité verticale, vue en plan).
            x_origin, y_origin = paroi_origin(sys_data)
            origin_sys = self.data[sys_data["etage"]][sys_name]
            origin_sys["X origine"] = x_origin * si.m
            origin_sys["Y origine"] = y_origin * si.m
            if gable:
                origin_sys["Pignon"] = pignon_mode
            for wall_data in sys_data["walls"]:
                kept = []
                for panel in wall_data["panels"]:
                    zs = panel.get("z_positions") or [panel.get("z_panel") or 0.0]
                    z0 = min(float(z) for z in zs) / 1000
                    h_panel, h_ref = panel["h_panel"], None
                    if h_cut is not None:
                        # Pignon à diaphragme d'étage : panneau recoupé à la hauteur de l'égout.
                        if z0 >= h_cut - 1e-3:
                            continue
                        h_panel = min(h_panel, (h_cut - z0) * 1000)
                    elif gable:
                        # Rampant contreventant : la pile doit aussi couvrir la hauteur locale sous le rampant.
                        if panel.get("covers_rampant") is False:
                            continue
                        h_ref = (z0 * 1000 + h_panel) if h_panel else None
                    kept.append((panel, h_panel, h_ref))
                if not kept:
                    continue
                position, l_mob = wall_data["position"], wall_data["l_MOB"]
                if len(kept) < len(wall_data["panels"]):
                    # Longueur du mur ramenée aux seuls panneaux retenus (bras de levier de F_t,Ed).
                    spans = [
                        (float(x), float(x) + float(p["b_panel"]))
                        for p, _, _ in kept
                        for x in (p.get("x_positions") or [p.get("x_panel")])
                        if x is not None
                    ]
                    if spans:
                        position = min(a for a, _ in spans) / 1000
                        l_mob = max(b for _, b in spans) / 1000 - position
                sides = {p["position_panel"] for p, _, _ in kept}
                ext, inte = "Extérieur" in sides, "Intérieur" in sides
                wall_name = self.add_wall_to_sys(
                    sys_name,
                    position=position,
                    l_MOB=l_mob,
                    couturage_ext_rive=couturage_ext_rive if ext else 0,
                    couturage_ext_inter=couturage_ext_inter if ext else 0,
                    couturage_int_rive=couturage_int_rive if inte else 0,
                    couturage_int_inter=couturage_int_inter if inte else 0,
                    Ff_Rk_ext=Ff_Rk_ext,
                    Ff_Rk_int=Ff_Rk_int,
                    Kser_ext=Kser_ext,
                    Kser_int=Kser_int,
                    g_k_lin=g_k_sys,
                    w_up_lin=w_up_sys,
                )
                keys = {}
                for panel, h_panel, h_ref in kept:
                    keys[panel["key"]] = self.add_panel_to_wall(
                        wall_name,
                        h_panel=h_panel,
                        b_panel=panel["b_panel"],
                        number=panel["number"],
                        position_panel=panel["position_panel"],
                        on_top_of=keys.get(panel.get("on_top_of")),
                        h_ref=h_ref,
                    )
                    epaisseur = self._val(self._connecteurs[panel["position_panel"]].beam_1.b) * 1e3
                    if panel.get("thickness") and abs(panel["thickness"] - epaisseur) > 0.5:
                        logger.warning(
                            "Import Cadwork : panneau %s d'épaisseur %s mm dans Cadwork, %s mm pour le connecteur %s.",
                            keys[panel["key"]],
                            panel["thickness"],
                            round(epaisseur, 1),
                            panel["position_panel"].lower(),
                        )
        return mapping

    def _get_Kser_panel(self, b: float, h: float, k_ser_r: float, k_ser_i: float):
        """
        Calcul la raideur du panneau.

        Args:
            b (float): largeur du panneau.
            h (float): hauteur du panneau.
            k_ser_r (float): raideur du panneau.
            k_ser_i (float): raideur du panneau.
        """
        if b == 0 * si.mm or h == 0 * si.mm:
            raise ValueError("Dimensions de panneau invalides: b et h doivent être non nulles.")
        if k_ser_r == 0 * si.N / si.mm**2:
            raise ValueError("Raideur linéique de rive nulle (k_ser_r): vérifier Kser et les couturages de rive.")
        K_p = (2 / (k_ser_r * (b + h / 3) + k_ser_i * h / 6) + 2 * h**2 / (k_ser_r * b**2 * (h + b / 3))) ** -1
        return K_p

    def _get_Kser_panel_stack(self, top_panel_name: str, bottom_panel_name: str):
        """
        Calcul la raideur du panneau en pile.

        Args:
            top_panel_name (str): nom du panneau supérieur.
            bottom_panel_name (str): nom du panneau inférieur.
        """
        k2 = self.data_Kser_panels.loc[top_panel_name]["Kser,p unit."]
        k1 = self.data_Kser_panels.loc[bottom_panel_name]["Kser,p unit."]
        k_equi = (k1 * k2) / (k1 + k2)
        return k_equi

    def _k_panel(self):
        """
        Calcul la raideur des panneaux.
        """
        df_kp = pd.DataFrame(
            columns=[
                "Étage",
                "Type",
                "Épaisseur",
                "Largeur",
                "Hauteur",
                "Nombre",
                "Kser,p unit.",
                "Kser,p,ref",
                "Coeff. équivalence",
            ]
        )
        df_kp.index.name = "Panneau"
        K_p_ref = {}
        for etage, sys in self.data.items():
            for sys_name, sys_wall in sys.items():
                h_sys = sys_wall["Hauteur du système de mur"]
                for wall_name, wall in sys_wall["Murs"].items():
                    if wall.get("Kser ext", None) is not None:
                        kser_ext = wall["Kser ext"]
                        couturage_ext_rive = wall["Couturage ext. rive"]
                        couturage_ext_inter = wall["Couturage ext. intermédiaire"]
                    if wall.get("Kser int", None) is not None:
                        kser_int = wall["Kser int"]
                        couturage_int_rive = wall["Couturage int. rive"]
                        couturage_int_inter = wall["Couturage int. intermédiaire"]

                    for panel_name, panel in wall["Panneaux"].items():
                        # On limite la largeur efficace de contreventement des panneaux
                        if not panel["Contreventement"]:
                            continue

                        if panel["Position"] == "Extérieur":
                            k_ser_r = kser_ext / couturage_ext_rive
                            k_ser_i = kser_ext / couturage_ext_inter
                        else:
                            k_ser_r = kser_int / couturage_int_rive
                            k_ser_i = kser_int / couturage_int_inter

                        h = panel["Hauteur"]
                        b = panel["Largeur"]
                        K_p = self._get_Kser_panel(b, h, k_ser_r, k_ser_i)

                        df_kp.loc[panel_name] = [
                            etage,
                            panel["Type"],
                            panel["Epaisseur"],
                            b,
                            h,
                            panel["Nombre"],
                            K_p,
                            None,
                            None,
                        ]
                        if K_p > K_p_ref.get(etage, 0 * si.N / si.mm):
                            K_p_ref[etage] = K_p

        # Trier par index (nommé 'Panneau') au lieu d'une colonne inexistante
        df_kp.sort_index(inplace=True)
        for panel_name, panel in df_kp.iterrows():
            etage = panel["Étage"]
            df_kp.loc[panel_name, "Kser,p,ref"] = K_p_ref.get(etage, 0 * si.N / si.mm)
            C_eq = panel["Kser,p unit."] / K_p_ref.get(etage, 0 * si.N / si.mm)
            df_kp.loc[panel_name, "Coeff. équivalence"] = C_eq

        return df_kp

    def get_Kser_wall(self) -> "pd.DataFrame":
        """Calcule et retourne la raideur de glissement ELS de chaque système de mur.

        Agrège les raideurs de panneaux (Kser,p) et de murs selon la méthode de la
        section §9.2.4 de l'EN 1995-1-1. Peuple également les attributs
        data_Kser_panels et data_Kser_walls.

        Returns:
            pd.DataFrame: Tableau data_Kser_sys_walls indexé par le nom du système de mur,
                avec les colonnes ["Étage", "Kser système de mur", "Coeff. équivalence", "Kser,p,ref"]
                (Kser en N/mm).
        """
        self.data_Kser_panels = self._k_panel()
        # Colonnes alignées avec les valeurs calculées: [Étage, Kser, Coeff, Kser,p,ref]
        self.data_Kser_sys_walls = pd.DataFrame(
            columns=["Étage", "Kser système de mur", "Coeff. équivalence", "Kser,p,ref"]
        )
        self.data_Kser_sys_walls.index.name = "Système de mur"
        self.data_Kser_walls = pd.DataFrame(columns=["Étage", "Kser mur", "Coeff. équivalence", "Kser,p,ref"])
        self.data_Kser_walls.index.name = "Mur"

        for etage, sys in self.data.items():
            for sys_name, sys_wall in sys.items():
                k_sys_wall = [etage, 0, 0, 0]

                for wall_name, wall in sys_wall["Murs"].items():
                    k_wall = [etage, 0, 0, 0]

                    # on gère d'abord les panneaux en pile
                    already_reported = []
                    for top_panel_name in self._list_on_top_of:
                        if top_panel_name not in wall["Panneaux"].keys():
                            continue

                        top_panel = wall["Panneaux"][top_panel_name]
                        bottom_panel_name = top_panel["On top of"]
                        bottom_panel = wall["Panneaux"][bottom_panel_name]

                        # on vérifie que les deux panneaux sont des panneaux de contreventement, si ce n'est pas le cas alors,
                        # les panneaux sont considérés comme des panneaux simples
                        if not top_panel["Contreventement"] or not bottom_panel["Contreventement"]:
                            continue
                        kser_equi = self._get_Kser_panel_stack(top_panel_name, bottom_panel_name)
                        Kp_ref = self.data_Kser_panels.loc[bottom_panel_name]["Kser,p,ref"]
                        coef_equi = kser_equi / Kp_ref
                        k_wall[1] = k_wall[1] + bottom_panel["Nombre"] * kser_equi
                        k_wall[2] = k_wall[2] + bottom_panel["Nombre"] * coef_equi
                        k_wall[3] = Kp_ref

                        already_reported.append(bottom_panel_name)
                        already_reported.append(top_panel_name)

                    # on gère ensuite les panneaux simples
                    for panel_name, panel in wall["Panneaux"].items():
                        if not panel["Contreventement"] or panel_name in already_reported:
                            continue
                        k_wall[1] = k_wall[1] + panel["Nombre"] * self.data_Kser_panels.loc[panel_name]["Kser,p unit."]
                        k_wall[2] = (
                            k_wall[2] + panel["Nombre"] * self.data_Kser_panels.loc[panel_name]["Coeff. équivalence"]
                        )
                        k_wall[3] = self.data_Kser_panels.loc[panel_name]["Kser,p,ref"]
                        k_sys_wall[3] = self.data_Kser_panels.loc[panel_name]["Kser,p,ref"]
                    self.data_Kser_walls.loc[wall_name] = k_wall
                    k_sys_wall[1] = k_sys_wall[1] + k_wall[1]
                    k_sys_wall[2] = k_sys_wall[2] + k_wall[2]
                self.data_Kser_sys_walls.loc[sys_name] = k_sys_wall

        self._eff_centers = {}
        # Raideurs brutes : la géométrie en plan (_sys_wall_geometry) ne doit pas bouger avec les exclusions.
        self._Kser_walls_raw = self.data_Kser_walls["Kser mur"].copy()
        if self.continuite_verticale:
            self._apply_vertical_continuity()

        # Trier par index (nommés 'Système de mur' et 'Mur')
        self.data_Kser_sys_walls.sort_index(inplace=True)
        self.data_Kser_walls.sort_index(inplace=True)
        return self.data_Kser_sys_walls

    def _FivRd(
        self,
        b_i: si.mm,
        h: si.mm,
        s: si.mm,
        F_f_Rk: si.kN,
        coef_double_panel: float = 1,
        K_mod: float = 1,
        gamma_M: float = 1.3,
    ):
        """
        Calcul la valeur de calcul (design) de la capacité résistante d'un panneau au contreventement.

        Args:
            b_i (si.mm): Largeur du panneau en mm.
            h (si.mm): Hauteur du panneau en mm.
            s (si.mm): Entraxe des organes en mm.
            F_f_Rk (si.kN): Capacité résistante caractéristique de cisaillement de l'organe en kN.
            K_mod (float, optional): Coefficient de modification Kmod. Defaults to 1.
            gamma_M (float, optional): Coefficient de matériaux. Par défaut 1.3 pour les assemblages.
        """
        if b_i >= h / 2:
            c_i = 1
        else:
            c_i = b_i / (h / 2)
        F_f_Rd = F_f_Rk * K_mod / gamma_M
        F_iv_Rd = (1.2 * coef_double_panel * F_f_Rd * b_i * c_i) / s
        return F_iv_Rd, c_i, coef_double_panel

    def _vertical_line_relief(self, wall: dict, g_k=None):
        """Réduction du soulèvement par les charges linéiques : (GAMMA_G_INF·g_k − w_up)·l/2 (négative si le vent l'emporte).

        g_k remplace la charge en tête du mur (ex. charge cumulée des étages supérieurs).
        """
        g_k = wall.get("Charge linéique G") if g_k is None else g_k
        q = self.GAMMA_G_INF * (g_k or 0 * si.kN / si.m)
        q = q - (wall.get("Charge linéique vent ascendante") or 0 * si.kN / si.m)
        return q * wall["Longueur"] / 2

    def _FtEd(self, wall_name: str):
        """
        Calcul l'effort de soulèvement d'un mur au contreventement.

        Équilibre du mur autour de son montant comprimé : la charge linéique permanente
        (pondérée par GAMMA_G_INF) s'oppose au moment de renversement. Effort nul si le mur ne se soulève pas.

        Args:
            wall_name (str): Nom du mur.
        """
        sys_wall = self.data_sys_walls[wall_name.split("_")[0]]
        wall = self.data_walls[wall_name]
        Fv_i_Ed_wall = self.data_walls_loads.loc[wall_name]["Fv,Ed,i ELU"]
        Ft_Ed = abs(Fv_i_Ed_wall) * sys_wall["Hauteur du système de mur"] / wall["Longueur"]
        if wall.get("Charge linéique G") or wall.get("Charge linéique vent ascendante"):
            Ft_Ed = max(Ft_Ed - self._vertical_line_relief(wall), 0 * si.N)
        return Ft_Ed

    def taux_walls(self) -> "pd.DataFrame":
        """Calcule les taux de travail ELS et ELU en contreventement pour tous les éléments MOB.

        Peuple trois tableaux d'attribut accessibles après l'appel :

        - taux_FvRd_panels : taux de cisaillement de chaque panneau (F_iv,Ed / F_iv,Rd en %).
        - taux_FvRd_walls : taux de cisaillement de chaque mur (F_w,Ed / F_w,Rd en %).
        - taux_FvRd_sys_walls : taux de cisaillement et de déplacement ELS de chaque système de mur.

        Note:
            Appelle get_Kser_wall en interne. Les efforts peuvent être issus de
            calculate_loads_and_deformations ou fournis directement dans add_sys_wall.

        Returns:
            pd.DataFrame: Tableau taux_FvRd_walls indexé par le nom du mur, avec les colonnes
                ["Étage", "Fw,v,Ed", "Fw,v,Rd", "Taux cisaillement (%)"].
        """
        self.taux_FvRd_panels = pd.DataFrame(
            columns=["Étage", "Fiv,Ed", "ci", "Coeff. panneau double", "Fiv,Rd", "Taux cisaillement (%)"]
        )
        self.taux_FvRd_panels.index.name = "Panneau"
        self.taux_FvRd_walls = pd.DataFrame(columns=["Étage", "Fw,v,Ed", "Fw,v,Rd", "Taux cisaillement (%)"])
        self.taux_FvRd_walls.index.name = "Mur"
        self.taux_FvRd_sys_walls = pd.DataFrame(
            columns=[
                "Étage",
                "Fsw,v,Ed",
                "Fsw,v,Rd",
                "Taux cisaillement (%)",
                "Déplacement",
                "Critère ELS",
                "Taux déplacement (%)",
            ]
        )
        self.taux_FvRd_sys_walls.index.name = "Système de mur"

        self.get_Kser_wall()

        for etage, sys in self.data.items():
            for sys_name, sys_wall in sys.items():
                K_sw = self.data_Kser_sys_walls.loc[sys_name]["Kser système de mur"]
                Fv_Rd_sys_walls = 0

                # Si des charges manuelles sont données
                direct_loads = sys_wall.get("Fv_Ed_ELU", None)
                if direct_loads:
                    F_sw_Ed = direct_loads
                    F_sw_Ed_ELS = sys_wall.get("Fv_Ed_ELS", 0 * si.kN)
                    delta_v_sw_Ed = abs(F_sw_Ed_ELS / K_sw) if self._val(K_sw) else np.nan
                else:
                    F_sw_Ed = self.data_sys_walls_loads.loc[sys_name]["Fv,Ed,i ELU"]
                    delta_v_sw_Ed = abs(self.data_sys_walls_loads.loc[sys_name]["delta,v,Ed,i ELS"])

                for wall_name, wall in sys_wall["Murs"].items():
                    K_w = self.data_Kser_walls.loc[wall_name]["Kser mur"]
                    Fv_Rd_walls = 0

                    if direct_loads:
                        if self._val(K_sw):
                            F_w_Ed = self._distribute_force_by_stiffness(direct_loads, K_w, K_sw)
                        else:
                            F_w_Ed = direct_loads / len(sys_wall["Murs"])
                        if not hasattr(self, "data_walls_loads"):
                            self.data_walls_loads = pd.DataFrame(
                                index=self.data_walls.keys(),
                                columns=["Étage", "Fv,Ed,i ELU", "Ft,Ed,i ELU (soulèvement)"],
                            )
                        self.data_walls_loads.loc[wall_name, "Fv,Ed,i ELU"] = F_w_Ed
                        self.data_walls_loads.loc[wall_name, "Ft,Ed,i ELU (soulèvement)"] = self._FtEd(wall_name)
                    else:
                        F_w_Ed = self.data_walls_loads.loc[wall_name]["Fv,Ed,i ELU"]

                    for panel_name, panel in wall["Panneaux"].items():
                        if not panel["Contreventement"]:
                            continue

                        # Si des charges manuelles sont données
                        if direct_loads:
                            F_f_Ed = self._distribute_force_by_stiffness(
                                F_w_Ed,
                                self.data_Kser_panels.loc[panel_name]["Kser,p unit."],
                                self.data_Kser_walls.loc[wall_name]["Kser mur"],
                            )
                        else:
                            F_f_Ed = self.data_panels_loads.loc[panel_name]["Fv,Ed,i ELU"]

                        # Connecteur avec distance de couturage et capacité résistante caractéristique de cisaillement de l'organe
                        con = self._connecteurs[panel["Position"]]
                        if panel["Position"] == "Extérieur":
                            couturage_rive = wall["Couturage ext. rive"]
                            F_f_Rk = wall["Ff,Rk ext"]
                            K_mod = sqrt(con.beam_1._get_k_mod("Instantanee") * con.beam_2._get_k_mod("Instantanee"))
                        else:
                            couturage_rive = wall["Couturage int. rive"]
                            F_f_Rk = wall["Ff,Rk int"]
                            K_mod = sqrt(con.beam_1._get_k_mod("Instantanee") * con.beam_2._get_k_mod("Instantanee"))

                        # Calcul de la valeur de calcul (design) de la capacité résistante d'un panneau au contreventement
                        # c_i = b_i / (h/2) avec h la hauteur du mur (EN 1995-1-1 éq. 9.22).
                        F_f_Rd, c_i, coef_double_panel = self._FivRd(
                            panel["Largeur"],
                            panel.get("Hauteur de référence") or sys_wall["Hauteur du système de mur"],
                            couturage_rive,
                            F_f_Rk,
                            self.COEFF_DOUBLE_PANEL[panel["Panneau double"]],
                            K_mod,
                            gamma_M=1.3,
                        )

                        # Taux de travail panneau
                        self.taux_FvRd_panels.loc[panel_name] = [
                            etage,
                            F_f_Ed,
                            c_i,
                            coef_double_panel,
                            F_f_Rd,
                            self._ratio_percent(F_f_Ed, F_f_Rd),
                        ]
                        Fv_Rd_walls = Fv_Rd_walls + F_f_Rd * panel["Nombre"]

                    # Taux de travail mur
                    self.taux_FvRd_walls.loc[wall_name] = [
                        etage,
                        F_w_Ed,
                        Fv_Rd_walls,
                        self._ratio_percent(F_w_Ed, Fv_Rd_walls),
                    ]
                    Fv_Rd_sys_walls = Fv_Rd_sys_walls + Fv_Rd_walls

                # critère ELS
                crit_ELS = round(sys_wall["Hauteur étage"] / self.CRITERE_ELS, 2)
                # Taux de travail système de mur
                self.taux_FvRd_sys_walls.loc[sys_name] = [
                    etage,
                    F_sw_Ed,
                    Fv_Rd_sys_walls,
                    self._ratio_percent(F_sw_Ed, Fv_Rd_sys_walls),
                    delta_v_sw_Ed,
                    crit_ELS,
                    float("inf") if not self._val(K_sw) else round(abs(delta_v_sw_Ed * 100 / crit_ELS), 2),
                ]

        return self.taux_FvRd_walls

    def taux_ancrage(
        self,
        montant: object,
        lisse_basse: object,
        lisse_impl: object,
        Ft_Rk_wood: si.kN = 0,
        Ft_Rd_concrete: si.kN = 0,
        Fv_Rk_anc_lb: si.kN = 0,
        e_anc_lb: si.mm = 0,
        Fv_Rk_anc_li: si.kN = 0,
        e_anc_li: si.mm = 0,
        etage: str = None,
    ) -> "pd.DataFrame":
        """Calcule les taux de travail des ancrages pour tous les murs vérifiés.

        Effectue trois vérifications pour chaque mur :

        1. Équerre de soulèvement (traction) : F_t,Ed / min(F_t,Rd,bois, F_t,Rd,béton).
        2. Ancrage lisse basse sur lisse d'implantation : F_v,Ed / F_v,anc,lb,Rd.
        3. Ancrage lisse d'implantation au sol : F_v,Ed / F_v,anc,li,Rd.

        Le nombre d'ancrages est au minimum de 2 par mur pour chaque lisse, même lorsque
        l'entraxe demandé est supérieur à la longueur du mur.

        Note:
            taux_walls doit être appelé avant taux_ancrage pour peupler data_walls_loads.

        Args:
            montant (Barre): Montant de l'ossature bois portant l'équerre de traction,
                issu de Barre ou dérivé (EC5_Element_droit). Fournit le Kmod.
            lisse_basse (Barre): Lisse basse, issue de Barre ou dérivé. Fournit le Kmod.
            lisse_impl (Barre): Lisse d'implantation, issue de Barre ou dérivé. Fournit le Kmod.
            Ft_Rk_wood (float): Capacité résistante caractéristique de traction de l'équerre
                dans le montant en kN (nef déjà pris en compte). Defaults to 0.
            Ft_Rd_concrete (float): Capacité résistante de calcul en traction de l'équerre
                dans le béton en kN. Defaults to 0.
            Fv_Rk_anc_lb (float): Capacité résistante caractéristique de cisaillement de l'ancrage
                unitaire de la lisse basse en kN (nef déjà pris en compte). Defaults to 0.
            e_anc_lb (float): Entraxe de l'ancrage unitaire de la lisse basse en mm. Defaults to 0.
            Fv_Rk_anc_li (float): Capacité résistante caractéristique de cisaillement de l'ancrage
                unitaire de la lisse d'implantation en kN (nef déjà pris en compte). Defaults to 0.
            e_anc_li (float): Entraxe de l'ancrage unitaire de la lisse d'implantation en mm. Defaults to 0.
            etage (str, optional): Nom de l'étage à vérifier. Si None, tous les étages
                sont vérifiés avec ces mêmes valeurs. Defaults to None.

        Returns:
            pd.DataFrame: Tableau taux_ancr_walls indexé par le nom du mur, avec les colonnes
                ["Étage", "Longueur mur", "Ft,Ed", "Ft,Rd", "Taux ancr. soulèvement (%)",
                "Fv,anc,Ed", "Fv,anc,lb,Rd", "Nbr ancr,lb", "entraxe anc,lb",
                "Taux ancr. lisse basse (%)", "Fv,anc,li,Rd", "Nbr ancr,li",
                "entraxe anc,li", "Taux ancr. lisse impl. (%)"].
        """
        Ft_Rk_wood = Ft_Rk_wood * si.kN
        Ft_Rd_concrete = Ft_Rd_concrete * si.kN
        Fv_Rk_anc_lb = Fv_Rk_anc_lb * si.kN
        Fv_Rk_anc_li = Fv_Rk_anc_li * si.kN
        e_anc_lb = e_anc_lb * si.mm
        e_anc_li = e_anc_li * si.mm
        self.taux_ancr_walls = pd.DataFrame(
            columns=[
                "Étage",
                "Longueur mur",
                "Ft,Ed",
                "Ft,Rd",
                "Taux ancr. soulèvement (%)",
                "Fv,anc,Ed",
                "Fv,anc,lb,Rd",
                "Nbr ancr,lb",
                "entraxe anc,lb",
                "Taux ancr. lisse basse (%)",
                "Fv,anc,li,Rd",
                "Nbr ancr,li",
                "entraxe anc,li",
                "Taux ancr. lisse impl. (%)",
            ]
        )

        for wall_name, wall in self.data_walls_loads.iterrows():
            if etage and wall["Étage"] != etage:
                continue
            Ft_Ed = abs(wall["Ft,Ed,i ELU (soulèvement)"])
            Fv_Ed = abs(wall["Fv,Ed,i ELU"])
            K_mod_montant = montant._get_k_mod("Instantanee")
            K_mod_lb = lisse_basse._get_k_mod("Instantanee")
            K_mod_li = lisse_impl._get_k_mod("Instantanee")
            long_wall = self.data_walls[wall_name]["Longueur"]
            nb_anc_lb = max(2, floor(long_wall / e_anc_lb))
            nb_anc_li = max(2, floor(long_wall / e_anc_li))
            Ft_Rd_wood = Ft_Rk_wood * K_mod_montant / Assemblage.GAMMA_M_ASS
            Fv_Rd_anc_lb = (Fv_Rk_anc_lb * K_mod_lb / Assemblage.GAMMA_M_ASS) * nb_anc_lb
            Fv_Rd_anc_li = (Fv_Rk_anc_li * K_mod_li / Assemblage.GAMMA_M_ASS) * nb_anc_li

            taux_soul = round(Ft_Ed * 100 / min(Ft_Rd_wood, Ft_Rd_concrete), 2)
            taux_lb = round(Fv_Ed * 100 / Fv_Rd_anc_lb, 2)
            taux_li = round(Fv_Ed * 100 / Fv_Rd_anc_li, 2)
            self.taux_ancr_walls.loc[wall_name] = [
                wall["Étage"],
                long_wall,
                Ft_Ed,
                min(Ft_Rd_wood, Ft_Rd_concrete),
                taux_soul,
                Fv_Ed,
                Fv_Rd_anc_lb,
                nb_anc_lb,
                e_anc_lb,
                taux_lb,
                Fv_Rd_anc_li,
                nb_anc_li,
                e_anc_li,
                taux_li,
            ]
        return self.taux_ancr_walls
