# Changelog

Toutes les modifications notables de ce projet seront documentées dans ce fichier.

Le format est basé sur [Keep a Changelog](https://keepachangelog.com/fr/1.1.0/),
et ce projet adhère au [Semantic Versioning](https://semver.org/lang/fr/).

## [Unreleased]

### Added
- **Catalogue vis ROTHOBLAAS** (`data/vis_bois.csv`) : ajout des gammes HBS PLATE, HBS PLATE EVO et des tirefonds KOP zingués marqués CE, avec géométries, résistances en traction et moments d'écoulement issus des fiches techniques ROTHOBLAAS. Les variantes inox AI571 et les longueurs KOP explicitement non marquées CE ne sont pas intégrées.
- **Vent, KredU directionnel** (`ec1/vent.py`) : `Murs_verticaux` calcule et expose `get_K_red_U(direction)` avec la dimension parallèle à chaque direction de vent ; `Vent.aire_reference_frottement` calcule l’aire Afr des surfaces parallèles au vent pour `Ffr` en excluant la bande amont `min(2b,4h)`.
- **Résultantes de vent par zonage** (`ec1/vent.py`) : `Vent.resultantes_Fw_zones(zones, qp)` calcule la résultante horizontale extérieure (murs + toiture) et les résultantes verticales nettes pour Cpi = +0,2 / −0,3, avec leurs points d application barycentriques signés `Σ(Fi·xi)/ΣFi` ; `Vent.centroide_polygone_3d` fournit le centre de surface exact des zones planes 3D.
- **Murs pignon MOB** (`ec5/cvt.py`, `ec5/cadwork`) : l'export Cadwork passe en version 5 avec `gable`, `h_left`/`h_right` et `top_profile` par paroi (continuité des panneaux jugée sur la hauteur locale sous le rampant). `MOB.load_cadwork_data(..., pignon="Diaphragme à l'étage" | "Rampant contreventant")` (clé `pignon` par paroi prioritaire) : diaphragme d'étage = système à la hauteur d'égout, panneaux recoupés à ce niveau et partie haute non contreventante ; rampant contreventant = test h/b > 4 et c_i avec la hauteur de paroi en tête de chaque panneau (`add_panel_to_wall(h_ref=...)`), soulèvement à la hauteur du faîtage, avertissement méthode A hors cadre strict. Continuité des panneaux de pignon jugée jusqu'à l'égout, avec un indicateur `covers_rampant` par panneau (pile couvrant aussi la hauteur sous le rampant, exigée en mode rampant) ; longueur du mur ramenée aux panneaux retenus ; pignon triangulaire sans hauteur sous égout écarté en mode diaphragme d'étage.
- **Charge G en tête de mur par étage** (`ec5/cvt.py`) : `MOB.load_cadwork_data(..., g_k_lin_etages={etage: kN/m})` affecte à chaque étage la charge permanente portée en tête de ses murs (une clé `g_k_lin` de paroi reste prioritaire, `g_k_lin` sert de valeur par défaut). `calculate_building_loads` descend cette charge de mur en mur (appuis en plan, au prorata des recouvrements) et retranche au soulèvement la charge cumulée `0,9·(g_k,tête + Σg_k,sup)·l/2` ; détail par mur dans `data_g_k_walls`.
- **Origine des parois Cadwork** (`ec5/cadwork`) : l'export passe en version 4 avec `x_origin`/`y_origin` (extrémité gauche de la paroi en plan) ; option `min_wall_height` (1 000 mm) qui exporte les parois plus basses (rives, bandeaux) en visualisation seulement.
- **Vent sur les MOB : résultantes par zone et vent vertical de toiture** (`ec5/cvt.py`) : `MOB.distribute_wind_loads(resultants)` répartit des résultantes horizontales `{Fw_Ed_ELS, Fw_Ed_ELU, XFw, YFw, ZFw}` sur les planchers par la règle du levier entre les deux niveaux qui encadrent `ZFw` (moitié basse du RDC reprise par les fondations, toiture au dernier plancher ; détail dans `data_wind_levels`) ; `calculate_building_loads` accepte directement cette liste. `MOB.distribute_roof_uplift(Fw_up_Ed, XFw_up, YFw_up)` répartit le vent vertical ascendant Fw↕ (ELU) en plaque rigide sur les murs du dernier étage (`data_roof_uplift` : charge moyenne et écart entre extrémités, valeurs négatives ramenées à 0 ; l'ancrage le plus chargé reprend `l·(w/2 + Δw/12)`), et `calculate_building_loads(..., Fw_up_Ed=…)` le descend jusqu'aux fondations : `Ft,Ed = max(Ft,brut + (w_up − 0,9·g_k)·l/2, 0)`. `add_wall_to_sys(w_up_lin=…)` et `load_cadwork_data(w_up_lin=…)` (clé `w_up_lin` par paroi) permettent aussi une charge ascendante saisie par mur.
- **MOB multi-étages : continuité verticale et descente des efforts** (`ec5/cvt.py`) : `MOB.calculate_building_loads(efforts={etage: {Fw_Ed_ELS, Fw_Ed_ELU, XFw, YFw}}, ...)` traite les étages du haut vers le bas ; le cisaillement et le soulèvement de chaque mur sont transmis au(x) mur(s) recouvert(s) de l'étage inférieur jusqu'aux fondations (`Ft,Ed = max(|Fv,Ed|·h/l + ΣFt,Ed,sup − 0,9·g_k·l/2, 0)`), et le déplacement ELS de l'étage intègre l'effort transmis. `MOB.vertical_continuity()` (`data_continuity`) exclut du contreventement un mur non continu sur toute la hauteur (ouverture à un étage au-dessus, pas de mur porteur en dessous ; recouvrement `RECOUVREMENT_MIN = 0,5`, alignement `TOL_ALIGNEMENT = 0,2 m`) et recentre la raideur des systèmes sur les murs conservés. Ordre des étages : argument `floors`, sinon altitude de base des parois (`z_base` exporté par Cadwork, `add_sys_wall(z_base=…)`), sinon RDC/R+x dans les libellés, sinon ordre de saisie avec avertissement.
- **Charge linéique stabilisante à l'import Cadwork** (`ec5/cvt.py`) : `MOB.load_cadwork_data(..., g_k_lin=…)` applique la charge permanente (kN/m) à tous les murs importés ; une clé `g_k_lin` d'une paroi du JSON la remplace pour cette paroi. Un avertissement signale les parois plus hautes que l'étage (pignons), dont la hauteur majore le soulèvement.
- **Positions exactes des panneaux Cadwork** (`ec5/cadwork`) : l’export MOB JSON passe en version 3 et inclut `x_panel`/`z_panel` ainsi que `x_positions`/`z_positions` de chaque panneau physique (mm, repère local de la paroi), pour permettre une reconstruction 3D fidèle dans OUREA-NoCode. Il exporte aussi l'épaisseur réelle des parois (`wall_thickness`), les ouvertures dimensionnées (`openings`), les systèmes non contreventés (`visual_systems`) et les panneaux physiques hors trumeau plein (`non_structural_panels`).
- **Import des MOB depuis Cadwork 3D** (`ec5/cadwork/ourocode_export_mob.py`, `MOB.load_cadwork_data`) : plugin Python Cadwork autonome (bibliothèque standard uniquement) qui exporte les « parois ossature » en JSON — une paroi = un système de mur, découpé en murs par les ouvertures, panneaux de contreventement filtrés par mots-clés/épaisseur, face extérieure/intérieure, panneaux empilés liés par `on_top_of`, position (`Xg`, `Yg`) et orientation (`alpha_sw`) en plan, étages BIM. `MOB.load_cadwork_data(path, couturages…)` relit ce fichier et régénère `add_sys_wall` / `add_wall_to_sys` / `add_panel_to_wall` avec les connecteurs du `MOB`.
- **Charge linéique stabilisante sur les MOB** (`ec5/cvt.py`) : `MOB.add_wall_to_sys(..., g_k_lin=…)` (kN/m, permanente caractéristique). L'effort de soulèvement devient `F_t,Ed = max(|F_v,Ed|·h/l − GAMMA_G_INF·g_k·l/2, 0)` avec `GAMMA_G_INF = 0,9` (EQU), au lieu de `F_v,Ed·h/l` seul qui majorait le dimensionnement des ancrages. Valeur sauvegardée par `save_walls_data` (clé `Charge linéique G`).

### Fixed
- **Trumeaux MOB : test h/b > 4 sur la hauteur du mur** (`ec5/cvt.py`) : `add_panel_to_wall` juge un panneau contreventant si `b ≥ h_mur/4` (EN 1995-1-1 §9.2.4.2), y compris pour les panneaux empilés et les largeurs résiduelles recoupées au bord d'une ouverture, qui étaient testés avec leur propre hauteur ; les bandes horizontales `b > 4h` restent exclues. `c_i = b_i/(h/2)` utilise aussi la hauteur du mur (éq. 9.22).
- **Continuité verticale MOB** (`ec5/cvt.py`) : un mur n'est porté que si les murs contreventants de l'étage inférieur le recouvrent sur au moins `RECOUVREMENT_MIN` de sa propre longueur (somme des recouvrements). Un trumeau étroit ou non contreventant sous une large ouverture ne rend plus continu le mur supérieur (taux infinis sur les trumeaux sans raideur).
- **Position en plan des murs Cadwork** (`ec5/cvt.py`) : `_sys_wall_geometry` part de l'extrémité réelle de la paroi (export v4, sinon déduite de `Xg` avec la pondération par largeur de panneau de l'export) au lieu de recentrer `Xg` sur les raideurs, ce qui décalait les murs jusqu'à 0,7 m et faussait la continuité verticale et la vue en plan.
- **Panneau double sur faces identiques** (`ec5/cvt.py`) : deux faces de même panneau, même organe et même `Ff,Rk` prennent le coefficient 1 (« Panneau et organe identiques ») ; la condition était inversée et retenait 0,75.
- **Soulèvement des murs MOB sans raideur** (`ec5/cvt.py`) : la répartition des efforts calcule désormais le ratio de raideur en valeur numérique avant de l'appliquer à la force. Un mur sans panneau contreventant dans un système raide reçoit bien un effort nul en newtons au lieu d'une grandeur en mètres, ce qui supprime le crash `Cannot subtract between m and N` lorsqu'une charge linéaire stabilisante est présente.
- **Panneaux Cadwork continus entre étages** (`ec5/cadwork`) : les colonnes de panneaux ne sont plus exigées du bas au haut exact de la paroi Cadwork ; une continuité verticale sans rupture sur au moins 80 % de la hauteur (`min_vertical_coverage`) suffit, ce qui retient les panneaux de 2,8 m avec retraits de rive ou continuité de plancher tout en rejetant les linteaux isolés. Les chaînes verticales séparées par une rupture sont évaluées indépendamment.
- **Panneaux Cadwork traversant une ouverture** (`ec5/cadwork`) : un panneau de contreventement n'est plus rejeté en entier lorsqu'il chevauche une ouverture ; il est découpé horizontalement dans chaque trumeau plein, avec des clés uniques par morceau, puis seules les portions hors contreventement restent non structurales.
- **Taux MOB d'un système sans raideur** (`ec5/cvt.py`) : un système ou mur sans panneau contreventant (trumeau élancé b < h/4, Kser nul) n'attire aucun effort ; `taux_walls` renvoie désormais 0 % au lieu de « inf » ; `calculate_loads_and_deformations` lui affecte un effort nul au lieu de NaN (0/0). Un effort non calculé (étage non résolu) reste « inf ».
- **Raideur des agrafes** (`ec5/assemblage`) : `Kser` utilise désormais le diamètre numérique en mm dans `d^0.8` au lieu de la grandeur physique, ce qui supprimait l’unité parasite `m^0.8` et faisait échouer les calculs de raideur des panneaux MOB.
- **Ancrages des petits murs MOB** (`ec5/cvt.py`) : `taux_ancrage` impose désormais au minimum 2 points de fixation par mur pour la lisse basse et la lisse d'implantation, même lorsque `floor(longueur/entraxe)` est inférieur à 2, au lieu de lever une erreur pour les trumeaux trop courts.
- **Étages BIM Cadwork dans les MOB** (`ec5/cvt.py`) : `calculate_loads_and_deformations(etage="RDC")` retombe sur l'unique étage importé même si son libellé BIM diffère (`"3 - R+1"`), au lieu de lever « Aucun élément de contreventement raide trouvé ». Les motifs `RDC` et `R+x` sont recherchés librement dans les libellés lorsque plusieurs étages existent.
- **MOB sans panneau contreventant** (`ec5/cvt.py`) : un trumeau trop étroit (rapport h/b > 4, donc raideur et résistance nulles) ne fait plus échouer `taux_walls` par division par zéro après un import Cadwork. Les systèmes sans raideur reçoivent un effort nul dans la répartition diaphragme et sont explicitement rapportés avec un taux infini au lieu de `NaN`/crash.
- **Sérialisation headless** (`mixins/serialization.py`) : `save_data` et `load_data` n'importent plus PySide6 lorsque `path` est fourni ; l'import/export JSON ou CSV fonctionne donc hors environnement Qt.
- **Export Cadwork (`ourocode_export_mob.py`)** : `TypeError: Unable to convert function return value to a Python type` sur `get_element_vertices` / `point_3d` dans Cadwork 3D. Le module `cadwork` (qui enregistre `point_3d`) est désormais importé, et seuls les parois ossature, ouvertures et panneaux sont interrogés.
- **`Toiture_4_pants._geo` à 90°** (`ec1/vent.py`) : la zone L de la fig. 7.9b (bande de profondeur e/10 le long des arêtiers au vent des versants latéraux) n'apparaissait pas, absorbée par M. Elle est désormais déclarée et déduite de M/N à surface de versant conservée.

## [2.4.0]

### Fixed
- **`Vent.Co_z` — Cas 1** (`ec1/vent.py`) : la formule 4.14-NA utilisait `exp(z − 10)` au lieu de `exp(−0,014·max(0, z−10))`, produisant un C₀ dément (~10⁷ au lieu de ~1,15). Le coefficient est borné à 1 minimum et un avertissement est émis si le résultat dépasse 1,15 (limite de validité de la formule AN).
- **`Vent.zone_vent` — communes d'outre-mer** (`ec1/vent.py`) : la zone « 2.5 » du fichier `carte_action_region.csv` était silencieusement tronquée en zone 2 (`int(2.5)`), calculant la Guadeloupe à 24 m/s au lieu de 36 m/s. Le département INSEE (971-976) détermine désormais le territoire (`DEPT_DOM`) et la vitesse cyclonique AN ; les communes sans zonage (975) lèvent un `ValueError` explicite au lieu d'un crash.
- **Permutation `b_bat`/`d_bat` jamais restaurée** (`ec1/vent.py`) : après instanciation de `Murs_verticaux`, `Toiture_1_pant`, `Toiture_2_pants`, `Toiture_isolee_1_pant` ou `Toiture_isolee_2_pants`, les dimensions restaient permutées (ex. `b_bat=20, d_bat=30` pour 30×20), corrompant `K_red_U` et tout consommateur en aval.
- **`Toiture_terrasse_acrotere`** (`ec1/vent.py`) : `hp=0` (terrasse à rives vives) levait un `ValueError` alors que le tableau 7.2 couvre ce cas — `type_terrasse` devient `"Rives vives"` automatiquement. `hp/h < 0,025` retombe sur la borne tabulée la plus basse au lieu d'échouer.
- **`Toiture_2_pants._geo` à 90°** (`ec1/vent.py`) : la zone G était incohérente (`Longueur` et `Surface` calculées avec deux formules différentes, surface ~×2,7). Conformément à la fig. 7.8(c), chaque versant porte un F (e/4) au pignon puis G jusqu'au faîtage : `G = (b/2 − e/4) × e/10`.
- **`Toiture_1_pant._geo` à 90°** (`ec1/vent.py`) : conformément à la fig. 7.7(c), `G = b − e/2` et `H` porte sur toute la longueur `b` (au lieu de `b/2`).
- **`_Cr_z`** (`ec1/vent.py`) : pour `z > 200 m`, lève désormais un `ValueError` explicite (cohérent avec `_Iv_z`) au lieu de renvoyer `Cr(z_min)`.

### Added
- **`Toiture_4_pants`** (`ec1/vent.py`) : pressions sur toitures à quatre pans (EN 1991-1-4 §7.2.6, fig. 7.9, tab. 7.5). Zones F–N pour θ=0° et θ=90°, C_pe interpolés selon la pente du versant au vent (`alpha_toit` à 0°, `alpha_toit_90` à 90°) et l'aire chargée. Hypothèse : croupes symétriques à 45° en plan (`b_bat > d_bat` exigé).
- **`Toiture_multiple`** (`ec1/vent.py`) : pressions sur toitures à plusieurs versants (EN 1991-1-4 §7.2.7, fig. 7.10). `config="shed"` (sheds monopentes, facteurs 1 / 0,8 / 0,6 et cas pression −0,4) ou `"duopitch"` (versants symétriques multiples, 0,6·C_pe dès la 2ᵉ travée) ; zones F, G, J sur la face au vent, H et I par travée.
- **`ourocode/data/vent/vent_Cpe_toiture_4_pans.csv`** : tableau 7.5 EN 1991-1-4 (C_pe toitures à quatre pans).
- **`tests/test_EC1_Vent.py`** : tests de non-régression couvrant le zonage DOM, le coefficient orographique Cas 1, la restauration de `b_bat`/`d_bat`, les terrasses rives vives/acroteres, la géométrie des zones à 90°, les toitures à quatre pans et multiples.

## [2.3.2]

### Added
- **`Model_result.get_absolute_internal_force(..., unit="kN")`** : retourne un nombre en kN (effort) ou kN·m (moment) au lieu d'une grandeur physique, pour alimenter un argument numérique sans dépendre du préfixe d'affichage de forallpeople (500 N → « 500 »). Défaut inchangé (`"Physique"`).
- **`Traction.taux_t_d(N_t_Ed)`** (`ec3/element_droit/traction.py`) : taux de travail N_t,Ed / N_t,Rd (EN 1993-1-1 §6.2.3, équa 6.5) avec ajout à la synthèse. Permet de chaîner la vérification de section nette dans un graphe sans lire la propriété `Nt_Rd`, qui est un couple (latex, valeur).

### Fixed
- **`Assemblage.taux_F_v_Ed`** (`ec5/assemblage/assemblage.py`) : `AttributeError: 'Pointe' object has no attribute 'Fax_Rk_ass'` pour les « Autres pointes » avec `Fax_Ed ≠ 0` — `Fax_Rk_ass` (= `FaxRk × nfile × n`) n'était calculé que pour les pointes lisses/agrafes/boulons. Ajout d'un `AttributeError` explicite si `Fax_Rk()` n'a pas été exécuté au préalable, et le `raise f"..."` (qui levait une chaîne) devient un `ValueError`.
- **`Assemblage.__type_assemblage`** (`ec5/assemblage/assemblage.py`) : la détection du matériau ne repose plus sur un `try/except AttributeError` trop large. Tout objet sans `type_bois` était silencieusement classé « Métal » (risque de mauvaise détection d'une pièce bois) ; un échec de `caract_meca.loc["rhok"]` provoquait en outre un double enregistrement désalignant `_type_beam`. Désormais : `TypeError` explicite si la pièce n'est ni un élément bois (`type_bois`) ni un plat métallique (`t`), `ValueError` explicite si `type_bois` est inconnu ou `rhok` introuvable.
- **`Pointe`** (`ec5/assemblage/pointe.py`) :
  - `Fax_Rk` (minorations) : `TypeError: can't multiply sequence by non-int` dès que t2 < 12d — le tuple `(latex, valeur)` de `val()` était multiplié au lieu de sa valeur. La réduction `(t_pen/(4d) − 2)` est en outre désormais réservée aux pointes lisses : elle s'appliquait aussi aux « Autres pointes » entre 8d et 12d (facteur pouvant être ≤ 0).

## [2.3.1]

### Fixed
- **`Pointe`** (`ec5/assemblage/pointe.py`) — assemblage Bois/Métal avec plat métallique en pièce 1 :
  - `Fax_Rk` : `AttributeError: 'Plat' object has no attribute 'rho_k'` (`rho_k_head` lu inconditionnellement sur `beam_1`). Quand la pièce 1 est métallique, la traversée de tête dans le bois n'existe pas : `F_ax,Rk = F_ax,a,Rk` (retrait côté pointe uniquement), même convention que `_FaxaRkHead` pour les tirefonds.
  - Double cisaillement avec flasques métalliques extérieures : lève désormais `t1 = beam_1.t` et `t2 = min(b_beam_2, l - 2·t1 - l_pointe)` au lieu d'un `ValueError`, les modes J/K/L/M étant déjà implémentés dans `_FvRk_BoisMetal`.
  - Double cisaillement avec plaque métallique centrale : `self.t1` n'était jamais assigné (`AttributeError` différée).
  - `b_beam_2 = beam_2.t + 2` ajoutait **2 mètres** (littéral interprété en unité SI de base) au lieu de 2 mm — corrigé en `+ 2 * si.mm` (même correction dans `boulon.py` pour les tirefonds > 6 mm).
  - `_caracteristique_min` : le contrôle de pénétration minimale (t2 ≥ 8d pointes lisses, ≥ 6d autres) s'applique désormais dès que la pièce 2 est en bois (Bois/Métal inclus), pas seulement en Bois/Bois.
  - `prepercage` : `ValueError` explicite si la pièce demandée est métallique au lieu d'un `AttributeError` sur `rho_k`.
- **`MathUtilsMixin._convert_unit_physical`** : `AttributeError: module 'forallpeople' has no attribute 'cm'` lors d'un `_from_parent_class` (ex. brique Assemblage) quand une valeur en m devait être convertie vers une unité autre que mm (annotation non unitaire) : `si.cm`/`si.km` n'existent pas dans l'environnement « structural ». Les unités de comparaison sont désormais résolues sans erreur (`_unit_str`) et la valeur est renvoyée inchangée si aucune conversion ne s'applique.
- **`Tige.Fb_Rd`** (`ec3/assemblage/tige.py`) : la pression diamétrale utilisait la résistance ultime du boulon `fub` au lieu de celle de la plaque `fu` (EN 1993-1-8 tab. 3.4 : F_b,Rd = k1·αb·fu·d·t/γM2, `fub` n'intervenant que dans αb). Résultat surestimé d'un facteur fub/fu (≈ 2,2 pour un boulon 8.8 dans une plaque S235). Corrigé pour les deux branches (tête fraisée ou non).

## [2.3.0]

### Added
- **`MOB.add_concrete_wall`** (`ec5/cvt.py`) : murs béton (refends) participant au contreventement de l'étage. Raideur dans le plan d'une console encastrée (flexion + cisaillement) avec `Ecm` issu de `caracteristique_meca_beton.csv` et coefficient de fissuration (0,5 par défaut), ou raideur imposée via `K_override` (kN/mm). Efforts dans `data_concrete_loads` (V_Ed, M_base,Ed).
- **`MOB.show_plan`** : vue en plan matplotlib d'un étage — systèmes MOB (murs pleins / ouvertures), refends béton, centre de raideur/torsion, force résultante et excentricité, efforts repris par élément, coloration des murs selon leur taux de cisaillement. Export via `filepath`.
- **`MOB.synthese_torsion`** / `data_torsion` : centre de raideur, excentricités, raideurs Kx, Ky, K_theta et rayons de torsion par étage.
- **Répartition ELU avec Ku = 2/3 Kser** (EN 1995-1-1 §2.2.2(1)b, constante `MOB.RATIO_KU_KSER`) : les efforts ELU sont obtenus par une seconde résolution avec Ku pour les MOB et la raideur inchangée des murs béton (au lieu d'un simple rapport ELU/ELS). Résultat identique pour un contreventement uniquement bois. Centre de raideur ELU dans `data_torsion` (`xO ELU`, `yO ELU`) et affiché par `show_plan` s'il diffère du CR ELS.
- **Excentricité accidentelle** : paramètre `e_acc` de `calculate_loads_and_deformations` (enveloppe des cas ±e_acc).
- Tests `TestMOBDiaphragme` (équilibre, centre de raideur, symétrie, excentricité, refend béton, sauvegarde, visualisation).

### Changed
- **`EC3` - Géométrie automatique** : `Plat` calcule les caractéristiques de section (A, Avz, Avy, Iy, Iz, Wel, Wpl, i) d'un rectangle t × b, ou les charge depuis le catalogue via le nouveau paramètre `designation` (propagé par `_from_parent_class`). `Traction(A)`, `Compression(A, Iy, Iz)`, `Cisaillement(Av)` et `Flexion(W)` deviennent optionnels et sont déduits de la section si omis (`Flexion` : Wpl en classes 1-2, Wel en classe 3, paramètre `axe` ; `Cisaillement` : paramètre `axe_effort` → Avz/Avy ; `Flexion.Mc_V_Rd(Av=None, V_Ed)`).
- **`Compression`** : courbes de flambement déterminées automatiquement selon EN 1993-1-1 Tableau 6.2 si `courbe_flamb` est omis (`courbe_flamb_auto`) ; défaut `type_appuis_y/z = "Rotule - Rotule"` ; `Nb_Rd` utilise γM1 (éq. 6.47).
- **`EC3` - `_Profil` renommée `Profil`** (classe publique, sans alias) ; `Profil.liste(type)`, `Wply`/`Wplz` à `None` pour les UPN, `fy`/`fu` sur `max(tw, tf)` avec erreur au-delà de 80 mm.
- **`MOB.calculate_loads_and_deformations`** : réécrite avec un solveur matriciel générique de diaphragme rigide (u, v, theta) applicable aux MOB et aux murs béton. Les tableaux d'efforts sont complétés à chaque appel (ajout d'étages/systèmes) ; erreur explicite si le contreventement est instable (murs tous parallèles ou concourants).
- `save_walls_data` / `load_walls_data` : les murs béton sont sauvegardés (format `{"_MOB", "_concrete"}` uniquement s'il y a des murs béton, rétrocompatible).

### Fixed
- **`data/profil_acier.csv`** refait (IPE, IPN, HEA, HEB, HEM, UPN) en mm/mm²/mm³/mm⁴ : ancien fichier erroné (HEA uniquement, unités cm, colonnes décalées). Wel/Wpl/Avz recalculés depuis la géométrie ; Wpl des UPN non fournis.
- `Compression` : les valeurs par défaut de `type_appuis_y/z` (dict) et `courbe_flamb` (chaîne) provoquaient une erreur à l'instanciation.
- `Traction.Nt_Rd` : `Anet = 0` (sans trous) était considéré comme renseigné et renvoyait N_t,Rd = 0.
- `Objet._from_parent_class` : les grandeurs physiques annotées uniquement dans la classe cible (ex. `A` d'un `Profil` vers `Traction`) étaient transmises avec leur unité et multipliées une seconde fois.
- `Profil` : `Iy`/`Iz` n'étaient plus écrasés par l'inertie rectangulaire de `Plat`.
- `calculate_loads_and_deformations` : `gamma_sw` et `Kp_ref` hérités de la dernière itération de boucle, sommes de raideurs mélangeant les étages, affectations pandas chaînées (`df.loc[x][y] = …`) inopérantes en Copy-on-Write, étage par défaut (tuple) ignoré.
- `taux_walls` avec efforts manuels : le déplacement ELS était calculé `K × F` au lieu de `F / K`.
- `load_walls_data` : reconstruction de la liste des panneaux empilés (`on_top_of`).

## [2.2.0] - 2026-10-30

### Added
- **`mixins/serialization.py` (`_CompatUnpickler`)** : unpickler de compatibilité qui redirige les classes des fichiers `.oco` créés avec l'arborescence v1.x (`ourocode.eurocode.EC5_Element_droit`, `A0_Projet`, `EC1_Vent`, …) vers les nouveaux sous-packages (`ec5.element_droit`, `core`, `ec1`, …). Les anciens fichiers redeviennent ouvrables via `_open_object` / `_open_multiple_objects`. Limitation : la redirection s'opère par nom de classe ; des attributs renommés entre versions peuvent produire des objets incomplets.
- **`save_object(path)` / `_save_muliple_objects(object, path)` / `_open_multiple_objects(path)`** : paramètre `path` optionnel sur toutes les méthodes de persistance `.oco`, comme déjà le cas pour `save_data` / `_open_object`. Permet un usage headless (sans Qt).
- **Tests sérialisation** (`tests/test_A0_Projet.py`) : roundtrip `save_object`/`_open_object` et `_save_muliple_objects`/`_open_multiple_objects` par chemin, redirection `_CompatUnpickler` et rechargement d'un pickle écrit sous l'ancien chemin de module.
- **CI `test`** : matrice Python 3.12 / 3.13 / 3.14 et seuil de couverture `--cov-fail-under=60`.
- **Validation des entrées** dans les constructeurs clés via les nouveaux helpers `Objet._check_choice`, `Objet._check_dimension` et `Objet._flag` :
  - `Barre` : `b`, `h` strictement positifs ; `section`, `classe`, `cs` validés ; `effet_systeme` normalisé en booléen.
  - `Plat` : géométrie validée ; `classe_acier` dans le catalogue ; `classe_transv` limitée à 1–3 (classe 4 toujours non implémentée).
  - `Assemblage` : objets `beam_1`/`beam_2` validés ; `nfile`, `nCis` normalisés.
  - `Neige` : `exposition`, `type_toit` validés ; `blocage` normalisé.
  - `Vent` : `cat_terrain`, `cat_oro` validés ; `z` positif ; `CsCd` normalisé.
- **Tests de référence normative** (`tests/test_references_normatives.py`, 29 tests) : golden values calculées à la main pour le cas C24 b=100×h=300 (flexion §6.1.6, traction équa. 6.1, cisaillement avec K_cr), plus tests unitaires des helpers `_flag`, `_check_choice`, `_check_dimension` et du filtrage `_from_parent_class`.
- **Format `.oco` JSON versionné (`oco/1`)** : `save_object` et `_save_muliple_objects` écrivent désormais un JSON `{"_format", "_class", "data"}` — les `Physical` sont sérialisés en valeur/unité et les objets ourocode imbriqués par référence de classe. Les attributs non sérialisables en JSON (DataFrames, figures…) sont ignorés avec un avertissement. La lecture détecte automatiquement JSON vs pickle : les fichiers pickle hérités restent lisibles via `_CompatUnpickler` (lecture seule). La résolution de classe refuse tout module hors du package `ourocode`.
- **Extra `[mef]`** : `PyNiteFEA` et `pyvista[all,trame]` sont déplacés des dépendances principales vers l'extra `mef`. Les imports restent paresseux avec un message d'installation explicite. `full` inclut désormais `gui` + `mef` ; `test` référence `ourocode[mef]`.
- **CI `typecheck`** : nouveau job `pyright` (mode `basic`, ciblé sur `core/` et `mixins/`) en mode advisory (`continue-on-error`) — la base comporte encore des erreurs héritées, notamment les attributs dynamiques de `forallpeople` (`si.m`, `si.mm`…), le temps de les résorber.
- **Traçabilité des synthèses** : `SyntheseMixin._add_synthese_taux_travail` accepte les colonnes optionnelles « Clause normative » et « Combinaison » (dict ou tuple à 5 éléments). La ligne « Max » de `synthese_taux_travail` reporte la clause et la combinaison de la ligne gouvernante. Les principales vérifications EC5 (flexion, traction, compression, cisaillement) renseignent leur clause EN 1995-1-1.

### Changed
- **`mixins/serialization.py`** : factorisation des dialogues Qt (`_file_dialog_open` / `_file_dialog_save`) ; avertissement de sécurité documenté sur les méthodes `pickle` (un fichier `.oco` non fiable peut exécuter du code arbitraire).
- **Logging** : introduction de `logging.getLogger(__name__)` (`ourocode/__init__.py` pose un `NullHandler` sur le logger `"ourocode"`). Les `print()` de debug actifs dans `core/model_generator.py` et `ec1/exploitation.py` sont remplacés par des logs (`debug`/`info`).
- **`AGENTS.md`** : réécriture complète pour l'arborescence v2.x (`core`, `ec1`, `ec3`, `ec5`, `ec8`, `mixins`), hiérarchie de classes et conventions à jour.
- **`.gitignore`** : ajout de `coverage.json` ; le fichier précédemment suivi est retiré de l'index git.
- **`Objet._from_parent_class`** : les attributs hérités du parent sont désormais filtrés par les paramètres explicitement déclarés dans les signatures `__init__` de la classe cible et de ses parents (MRO). Les attributs privés, les états calculés (taux, dataframes, objets modèle) et les attributs ajoutés dynamiquement ne sont plus injectés dans le constructeur fils. La normalisation des `Physical` (pas de double unité) est conservée.
- **Pseudo-enums booléens** : normalisation via le nouveau helper `Objet._flag`. Les signatures conservent les tuples de choix (`effet_systeme: bool = ("False", "True")`) qui sont interprétés comme « premier élément = défaut » au lieu d'être truthy. Les `bool` natifs et les chaînes `"True"`/`"False"` restent acceptés ; toute autre chaîne lève un `ValueError`.
- **Ruff** : unification du lint et du formatage sur `ruff` (extra `dev` remplace `black` par `ruff`, formatage `ruff format` appliqué sur tout le dépôt). `F841` reste ignoré dans `ourocode/` (les assignations dans les fonctions `@handcalc` sont des labels LaTeX rendus) mais est actif dans `tests/`.
- **`pyproject.toml`** : correction de l'extra `full` qui référençait un extra `mef` inexistant.

## [2.1.8] - 2026-10-28

### Fixed
- **`ec5/feu/feu.py` (`Feu._get_section_reduction`)** : correction d'un `KeyError` (ex. `'Gauche'`) lorsqu'une face protégée a un temps de rupture de protection `tf` supérieur ou égal à la durée d'exposition `t_expo`. L'entrée `self._def[orientation]` n'était jamais assignée dans ce cas. Désormais, lorsque `t_expo <= tf`, la carbonisation est calculée à vitesse réduite `k2 * beta_n` entre `tch` et `t_expo` (EN 1995-1-2 §3.4.3.2), et `d_ef` est correctement renseigné.
- **`Verification_EC5._verify_combo_elu`** : correction du signe transmis à la vérification de traction, afin que les efforts normaux négatifs soient évalués comme des efforts positifs de traction, y compris en situation d'incendie.
- **`Verification_EC5._verify_combo_elu`** : prise en compte de l'effort tranchant selon `Vz` lorsque celui-ci est plus défavorable que `Vy`, pour les vérifications normales et incendie.
- **`Verification_EC5._verify_combo_elu`** : Correction du moment transmis à la vérification, ce dernier était inversé suite à un changement d'axe entre pynite et l'EC5.

### Added
- **`data/vis_bois.csv`** : catalogue de vis **ROTHOBLAAS** pour les assemblages bois.
  - Colonnes : `reference`, `d`, `d1`, `ds`, `dh`, `l`, `rho_a`, `fhead`, `ftensk`, `MyRk`.
  - Gammes couvertes : **VGZ**, **HBS**, **HBS EVO**, **TBS**, **TBS EVO**, **LBS**, **LBS EVO**.
  - Les références sont préfixées par `ROTHOBLAAS_<gamme>_` (ex : `ROTHOBLAAS_VGZ_VGZ9200`, `ROTHOBLAAS_HBS_EVO_HBSEVO660`).
  - Données issues des fiches techniques ROTHOBLAAS et de l'ETA-11/0030 : diamètres, longueurs commerciales, diamètres de filet/noyau/tige/tête, caractéristiques mécaniques (`ftens,k`, `My,k`) et paramètres de tête (`fhead,k`, `rho_a`).
  - Prêt à l'emploi pour alimenter les arguments du constructeur `Tirefond` (`ourocode/eurocode/ec5/assemblage/tirefond.py`).
- **`ourocode/eurocode/ec5/assemblage/tirefond.py` (`Vis_catalogue`)** : factory qui instancie automatiquement la bonne classe de tirefond (`Tirefond_inf_7` ou `Tirefond_sup_6`) à partir d'une référence du catalogue `vis_bois.csv`.
  - Le choix s'effectue selon le diamètre efficace `d1 * 1.1` (`<= 6 mm` → `Tirefond_inf_7`, `> 6 mm` → `Tirefond_sup_6`).
  - Les caractéristiques géométriques et mécaniques (`d`, `d1`, `ds`, `dh`, `l`, `rho_a`, `fhead`, `ftensk`, `MyRk`) sont lues directement dans le CSV.

## [2.1.6]

### Added
- **`ec1/neige.py` (`Neige.poussee_hydrostatique`)** : ajout du calcul de la poussée horizontale de neige hydrostatique selon l'EN 1991-1-3, modélisée par une distribution triangulaire sur une paroi verticale.
  - Calcul du coefficient de forme `mu_i`, de la hauteur de neige, de la pression maximale `q_h`, de la résultante linéaire `F_hl` et de sa hauteur équivalente d'application `h_eq`.

## [2.1.5]

### Fixed
- **`ec5/cvt.py` (`MOB._k_panel`, `MOB._get_Kser_panel`)** : sécurisation du calcul de raideur des panneaux contre les divisions par zéro.
  - Validation explicite des dimensions de panneau (`b`, `h`) et de la raideur linéique de rive (`k_ser_r`) avant application de la formule de `K_p`.
  - Remplacement des tests implicites de présence (`if wall.get('Kser ...')`) par des tests explicites `is not None` pour éviter les comportements ambigus avec les objets `forallpeople.Physical`.
- **`ec5/cvt.py` (`MOB.taux_ancrage`)** : sécurisation contre la division par zéro sur `Fv_Rd_anc_lb` et `Fv_Rd_anc_li` lorsque `e_anc_lb` ou `e_anc_li` dépasse la longueur du mur (`nb_anc = 0`). Levée d'un `ValueError` explicite indiquant le nom du mur, la longueur et l'entraxe fautif.

## [2.1.4]

### Added
- **`Verification_EC5`** : intégration de la vérification feu (EN 1995-1-2) dans le processus de vérification EC5.
  - Ajout du paramètre `t_expo` (durée d'exposition au feu en minutes, défaut 30) dans `__init__` et `verify`.
  - Vérifications feu (Flexion_feu, Compression_feu, Traction_feu, Cisaillement_feu) calculées uniquement pour les combinaisons contenant "FIRE" (ex: ELU_STR_ACC_FIRE).
  - Vérifications normales (Flexion, Compression, Traction, Cisaillement) calculées uniquement pour les combinaisons ne contenant pas "FIRE".
  - Configuration par défaut : aucune protection des faces (haut, bas, gauche, droite = "Aucune protection").
  - Logique de comparaison des contraintes pour déterminer le mode dominant : si `sigma_c_0_rd > max(sigma_m_rd_y, sigma_m_rd_z)`, la compression est considérée dominante et l'interaction flexion-compression est adaptée en conséquence. Cette logique s'applique aux combinaisons normales et FIRE.
- **`EC3` - Classe `Profil`** : nouvelle classe pour les profilés laminés acier selon EN 1993-1-1 en cours de développement.
  - Permet de générer des poutres en I ou H (IPE, HEA, HEB) à partir de désignations normalisées selon EN 10365.
  - Chargement automatique des caractéristiques géométriques depuis `data/profil_acier.csv` (h, b, tw, tf, r, A, Av, Iy, Iz, Wely, Welz, Wply, Wplz, iy, iz, masse).
  - Détermination automatique des propriétés mécaniques (fy, fu) selon la classe d'acier et l'épaisseur maximale (max(tw, tf)).
  - Hérite de `Plat` (au lieu de `Projet`) pour être compatible avec les classes de vérification (Compression, Traction, Cisaillement, Flexion) via `_from_parent_class`.
- **`data/profil_acier.csv`** : nouveau fichier de données contenant les caractéristiques géométriques des profils standards IPE (80-600), HEA (100-600), HEB (100-600) et UPN (80-200) selon EN 10365.
- **`tests/test_EC3_Element_droit.py`** : ajout de la classe `TestProfil` avec 10 tests couvrant l'initialisation (IPE, HEA, HEB), le chargement des caractéristiques géométriques, les propriétés mécaniques (fy, fu), les validations (désignation, classe acier, classe transversale) et la compatibilité avec Compression.

### Changed
- **`Compression_feu`** : séparation des paramètres `type_appuis` en `type_appuis_y` et `type_appuis_z` pour une gestion indépendante des conditions d'appui selon les axes de flambement, cohérente avec la classe `Compression` normale.

### Added (tests)
- **`tests/test_EC5_Verification.py`** : nouvelle classe `TestFireVerification` avec 4 tests couvrant la vérification feu :
  - Vérification que les combinaisons FIRE n'ont pas de vérifications normales.
  - Vérification que les combinaisons FIRE ont des vérifications feu.
  - Vérification que les combinaisons normales n'ont pas de vérifications feu.
  - Vérification que le paramètre `t_expo` est correctement utilisé.
- Fixture `fire_beam_verif` pour créer un modèle avec combinaisons FIRE (ELU_STR_ACC=True).

## [2.1.2]

### Fixed
- **`detect_continuous_members`** : correction du bug qui empêchait la détection de la continuité d'un arbalétrier (ou de toute barre) lorsqu'une contrefiche (ou autre barre transversale) était fixée en nœud intermédiaire (jonction T/Y). La contrainte de degré 2 au nœud a été supprimée : la colinéarité seule suffit à distinguer les barres continues des branchements. La recherche du voisin parcourt désormais toutes les barres du nœud pour trouver celle qui passe le test de continuité, et non plus uniquement la première trouvée. Les tests de `TestDetectContinuousMembers` ont été mis à jour en conséquence (2 nouveaux cas de régression : jonction T perpendiculaire et jonction T avec relâchement).
- **`Compression` / `_determine_compression_params` / `verification_EC5`** : correction du calcul des longueurs et conditions d'appui de flambement (EC5 §6.3.2). Trois bugs corrigés simultanément : (1) `Compression.__init__` utilisait un seul `type_appuis`/`coef_lef` appliqué identiquement aux axes y et z — remplacé par `type_appuis_y`/`type_appuis_z` et `coef_lef_y`/`coef_lef_z` indépendants (`coef_lef` conservé pour rétro-compatibilité) ; (2) `_determine_type_appuis` utilisait `Noeuds[0/1]` pour les nœuds d'extrémité (bug topologique) et ignorait les appuis intermédiaires — remplacé par `_determine_compression_params` qui découpe la barre en sous-portées via `_compute_spans` et détermine le `type_appuis` à chaque sous-portée via le nouveau helper `_type_appuis_between_nodes` ; (3) `verification_EC5` passait `type_appuis_z` pour les deux axes à `Compression` — désormais `lo_flamb_y`/`lo_flamb_z` (flambement, stockés séparément de `lo_rel_y`/`lo_rel_z`) et `type_appuis_y`/`type_appuis_z` sont transmis correctement par axe. Rétro-compatibilité assurée via fallback `lo_flamb_y → lo_rel_y` si la clé est absente du Design.
- **`_determine_flexion_params`** : correction du calcul des coefficients `coeflef_y` / `coeflef_z` sur les barres structurales multi-membrures. Un seul `coeflef` global était calculé pour l'ensemble de la barre et appliqué identiquement aux deux axes, sans tenir compte de la découpe en sous-portées par les appuis latéraux ni des différences de chargement par sous-portée. La méthode calcule désormais `(lo_rel, coeflef)` **par axe et par sous-portée** : pour chaque sous-portée délimitée par les appuis latéraux d'un axe, `_coeflef_for_span` détermine le coeflef local en fonction des charges verticales (distribuées, ponctuelle centrale, ponctuelle en bout) effectivement présentes sur ce segment ; la paire `(lo_rel × coeflef)` maximale — c'est-à-dire la plus défavorable — est retenue indépendamment pour Y et Z. Le helper `_compute_spans` a été introduit (refactorisation de `_compute_lo_rel`) pour exposer la liste des segments entre appuis.
- **`_compute_lo_rel` / `_determine_flexion_params`** : correction du bug de parcours topologique sur les barres structurales multi-membrures. Les deux méthodes utilisaient `Noeuds[0]`/`Noeuds[1]` directement, supposant à tort que toutes les barres FEM d'une chaîne sont orientées dans le même sens. Les nœuds d'extrémité et intermédiaires pouvaient ainsi être incorrects (ex : dernier nœud pointant vers le milieu de la chaîne plutôt que vers l'extrémité libre). Correction via le nouveau helper **`_ordered_chain_nodes(member_ids)`** qui parcourt la topologie réelle de la chaîne (en déduisant le sens de chaque barre depuis le nœud précédent), produisant une liste ordonnée `[(node_id, abscisse_mm), …]` fiable quelle que soit l'orientation des barres FEM individuelles.

### Added
- **`ourocode/eurocode/ec5/verification.py`** : nouvelle **classe `Verification_EC5(Projet)`** de vérification EC5 d'un modèle MEF complet (barres structurales continues ou non).
  - Factory :meth:`Verification_EC5.from_combinaison(combinaison, model_result)` qui hérite via `_from_parent_class([model_generator, combinaison])` des attributs Projet (ingénieur, nom, code INSEE, altitude) et attache la combinaison + le résultat MEF.
  - :meth:`verify(name, elu_filter="ELU_ALL", type_bat, pos_charge, coeflef_y, coeflef_z, type_appuis_compression, n_points)` **boucle sur toutes les combinaisons ELU** : pour chaque combo, `kmod` est dérivé via :meth:`Combinaison.min_type_load` et `γM` via :meth:`Combinaison.type_combi`, puis les efforts gouvernants (Nx signé, Vy, My, Mz) sont extraits via :meth:`Model_result.get_internal_force` (ciblage par `combo_name`). Pour chaque vérification (Flexion, Cisaillement, Traction **ou** Compression selon le signe de Nx), le taux maximum rencontré et la combinaison gouvernante associée sont retenus. La flexion inclut l'interaction flexo-compression/flexo-traction via `Flexion.taux_m_d(compression=…, traction=…)`. La flèche ELS (W_inst(Q), W_net,fin) est calculée indépendamment via le max tag-based.
  - :meth:`synthese(**kwargs)` : agrège toutes les barres structurales en un unique DataFrame trié par taux décroissant, avec gestion des erreurs (section manuelle, classe inconnue) en DataFrame secondaire.
  - Helpers privés : `_verify_combo_elu`, `_verify_fleche`, `_efforts_for_combo`, `_deflection`, `_resolve_section`, `_resolve_classe_bois`, `_design_or_default`, `_lo_mm`, `_check_state`, `_taux_to_df`.
  - Exposée depuis `ourocode.eurocode.ec5` via `__init__.py`.
- **`ourocode/eurocode/core/combinaison.py`** : nouvelle méthode `Combinaison.type_combi(name_combi) -> "Fondamentales" | "Accidentelles"` utilisée par `Verification_EC5` pour résoudre dynamiquement le coefficient partiel `γM` selon l'EC5 §2.4.1 (EN 1990 §6.4.3.2/3.3). Lève `ValueError` pour une combinaison non-ELU.
- **`tests/test_EC5_Verification.py`** : 18 tests d'intégration couvrant :
  - `Combinaison.type_combi` (Fondamentales, Accidentelles, ValueError hors ELU).
  - Factory `Verification_EC5.from_combinaison` : instanciation, héritage des attributs Projet depuis le modèle MEF, état valide pour `verify`.
  - Poutre simple 1 travée (DataFrame non vide, Flexion+Cisaillement+Flèche présents, Traction/Compression absents sans charge axiale, ordres de grandeur, combo gouvernante `ELU_STR 1.35G + 1.5Q`).
  - Boucle par combinaison : `min_type_load` retourne les bonnes durées par combo, cohérence entre `ELU_ALL` et `ELU_STR` en l'absence d'accidentelles.
  - Poutre continue 2 travées (auto-groupage + synthèse, tri décroissant, présence de la combo gouvernante).
- **`ourocode/eurocode/core/model_generator.py`** : nouveau concept de **barre structurale** regroupant une ou plusieurs barres FEM continues, pour préparer l'itération et la vérification Eurocode à l'échelle d'une barre physique (solive continue, panne sur plusieurs appuis, etc.).
  - `detect_continuous_members(angle_tol_deg=1.0)` : détection automatique des chaînes colinéaires de barres FEM partageant matériau/section, sans rotule (`teta_y`/`teta_z`) aux extrémités communes et sans T-junction.
  - `group_members(name, member_ids, role, classe_bois, cs, Hi, Hf, effet_systeme, type_element_fleche, lo_rel_y, lo_rel_z, comment)` : regroupement manuel avec configuration de design EC5.
  - `auto_group_continuous_members(angle_tol_deg, role, name_prefix, only_continuous, **design_kwargs)` : détection + regroupement en une passe.
  - `get_structural_member`, `get_all_structural_members`, `del_structural_member`, `iter_structural_members` : accès et itération.
  - Ajout de `"structural_members"` dans `self._data`.
- **`tests/test_model_generator.py`** : 17 tests couvrant la détection (continuité, rupture par section/matériau/rotule/T-junction/angle, tolérance angulaire, orientation inversée des extrémités) et la gestion des barres structurales (regroupement, validations, itération, auto-groupage).

## [2.0.0] - 2026-04-16

### Added
- **`ourocode/eurocode/core/renderer.py`** : nouveau module de rendu LaTeX maison, remplaçant `handcalcs` — compatible Python 3.12+.
  - Décorateur `@handcalc` basé sur l'AST (`ast` + `inspect`), sans dépendance à `innerscope`.
  - Rendu symbolique (noms → symboles LaTeX, grecs, indices), numérique (substitution des valeurs) et résultat final sur une même ligne (`override="short"`) ou sur trois lignes alignées (`override="long"`).
  - Extraction correcte des unités `forallpeople` via `str(x).rsplit()` → `\,\mathrm{...}`.
  - Support des fonctions `sqrt`, `sin`, `cos`, `tan`, `log`, `log10`, `exp`, `floor`, `ceil`, `abs`, `min`, `max`, `radians`.
  - Capture des variables de fermeture (closures), du scope module (globals) et des arguments positionnels.

### Changed
- **Suppression de la dépendance `handcalcs`** dans `pyproject.toml` — incompatible avec Python 3.13+ (bug `FrameLocalsProxy` dans `innerscope`).
- `requires-python` élargi à `>=3.12` (sans borne supérieure).
- Classifiers Python mis à jour : ajout `3.13`, `3.14`.
- Tous les imports `from handcalcs.decorator import handcalc` remplacés par `from ourocode.eurocode.core.renderer import handcalc` dans les modules EC1, EC5.
- **`ourocode/eurocode/ec1/exploitation.py`** : correction des séquences d'échappement invalides `"\["` / `"\]"` → `"\\["` / `"\\]"` dans le décorateur `@handcalc` de `alpha_A` (`SyntaxWarning` Python 3.14+).

### Changed (CI/CD)
- Migration du déploiement de la documentation vers l'action officielle GitHub Pages (`actions/deploy-pages@v4`).

## [1.11.3] - 2026-04-14

### Fixed
- Correction des docstrings `griffe`-incompatibles causant l'échec du job `docs` en CI (`mkdocs build --strict`) :
  - `ec5/feu/feu.py` : paramètre `Attention :` (non présent en signature) déplacé en section `Note`.
  - `ec5/feu/compression_feu.py` : noms `lo` et `type_appuis ` (avec espace) → `lo_y`, `lo_z`, `type_appuis`.
  - `ec5/feu/flexion_feu.py` : noms `lo_rel_y/z` et `coeflef_y/z` (caractère `/` invalide) → noms réels de la signature.
  - `ec5/assemblage/pointe.py` : suppression des `Args` erronés dans la docstring de la property `pince` (pas de paramètres).
- Retrait du flag `--strict` de `mkdocs build` dans `.github/workflows/ci.yml` — les warnings griffe sur `*args`/`**kwargs` non annotés ne sont pas bloquants.

### Changed
- **Amélioration des docstrings** — `ec1/vent.py` :
  - `Murs_verticaux.__init__` : zones A/B/C/D/E, calcul de `e`, interpolation C_pe.
  - `Toiture_terrasse_acrotere.__init__` : zones F/G/H/I, rapport hp/h, direction 0° uniquement.
  - `Toiture_1_pant.__init__` : zones F/G/H (0°/180°) et F_up/F_low/G/H/I (90°), Note sur alpha_toit unique.
  - `Toiture_2_pants.__init__` : zones F/G/H/I/J (0°) et F/G/H/I (90°), Note hypothèses (pentes égales, faîtage centré).
  - `Toiture_isolee_1_pant.__init__` : zones A/B/C, C_p nets, degré d'obstruction phi.
  - `Toiture_isolee_2_pants.__init__` : zones A/B/C/D, C_p nets.
  - `get_geo` / `get_Cpe` / `get_Cp` / `show_zonage` de toutes les classes ci-dessus : Returns documentés, référence §EN ajoutée.
- **Amélioration des docstrings** — `ec3/assemblage/soudure.py` :
  - `verif_soudure`, `beta_Lw1`, `cordon_frontal`, `cordon_lateral`, `cordon_oblique`, `cordon_pieces_obliques`, `critere_generale`, `soudure_discontinue`.
- **Amélioration des docstrings** — `ec3/assemblage/platine.py` :
  - `f_jd`, `c`, `taux_compression` (béton et bois), `taux_traction`.
- **Amélioration des docstrings** — `ec3/assemblage/tige.py` :
  - `FvRd`, `FtRd`, `pince_metal_boulon`, `Bp_Rd`, `taux_FvEd_FtEd`.

## [1.11.0] - 2026-04-13

### Added
- **Suite de tests unitaires complète (59% → 63% de couverture, 41 → 337 tests)** :
  - `test_A0_Projet.py` réécrit : couverture de `Projet`, `Objet` et des 4 mixins (`SerializationMixin`, `MathUtilsMixin`, `SyntheseMixin`, `DataLoaderMixin`).
  - `test_EC1_Exploitation.py` créé : `qk`, `Qk`, `alpha_A`, `alpha_n` pour toutes les catégories.
  - `test_EC3_Feu.py` créé : `_TemperatureGaz` (courbe ISO 834), `_CoeffFeu` (ky/kb/kp/kE/kw θ), `Feu_acier` (fire_data, c_a branches).
  - `test_EC3_Platine.py` créé : `Platine_assise_compression_beton` et `Platine_assise_compression_bois`.
  - `test_EC3_Element_droit.py` complété : `Nb_Rd` (toutes courbes a0/a/b/c/d), `Flexion` classe 3, `Mc_V_Rd` cisaillement élevé/faible, `Traction` Nt_Rd.
  - `test_EC5_BLC.py` créé : `Poutre_simple_decroissance` (init, héritage, résistances).
  - `test_EC5_Embrevement.py` créé : `Embrevement` init, profondeur auto/manuel, types (Bissectrice, Équerre p1/p2).
  - `test_EC5_Feu.py` complété : branches de protection (plâtre joints comblés/vides, pas d'exposition), faible élancement compression feu.
  - `test_EC0_Combinaison.py` : fixtures corrigées pour correspondre à l'API réelle de `Projet` et `Model_generator`.
  - `test_EC5_CVT.py` : suppression du `return` dans `test_K_panel`, extraction du helper `_setup_wall_with_panels`.

### Fixed
- Import conditionnel de `IPython` dans `core/objet.py` pour éviter une erreur si le module n'est pas installé.
- Correction du paramètre `section` manquant dans les tests CVT.

### Changed
- **Refactoring Phase 4 — Réexports & API courte** :
  - Création d'une API courte via `ourocode/__init__.py` : `from ourocode import Barre, Projet, Flexion, ...`
  - Réexports intermédiaires via `ourocode/eurocode/__init__.py` : `from ourocode.eurocode import Barre, Projet, ...`
  - Toutes les classes principales sont accessibles directement depuis le namespace racine.
  - Centralisation de `si.environment("structural")` dans `ourocode/__init__.py`.

- **Refactoring Phase 2 — Ajout des annotations de type retour** :
  - Ajout des return type hints (`-> tuple`, `-> dict`, `-> float`, `-> str`, `-> None`, `-> 'pd.Series'`, `-> 'pd.DataFrame'`) sur toutes les méthodes publiques.
  - Fichiers concernés :
    - `ec5/element_droit/` : `barre.py`, `compression.py`, `cisaillement.py`, `traction.py`, `flexion.py`
    - `ec5/assemblage/` : `assemblage.py`, `pointe.py`, `agrafe.py`, `boulon.py`, `broche.py`, `tirefond.py`, `embrevement.py`
    - `ec5/feu/` : `feu.py`, `cisaillement_feu.py`, `compression_feu.py`, `flexion_feu.py`, `traction_feu.py`
    - `ec5/cvt.py`
    - `ec8/sismique.py`

- **Refactoring Phase 1 — Restructuration complète du package** :
  - Création des sous-packages `core/`, `ec1/`, `ec3/`, `ec5/`, `ec8/` sous `ourocode/eurocode/`.
  - `A0_Projet.py` éclaté en `core/projet.py`, `core/batiment.py`, `core/model_generator.py`, `core/model_result.py`.
  - `EC0_Combinaison.py` → `core/combinaison.py`.
  - `objet.py` → `core/objet.py`.
  - `EC1_Neige.py`, `EC1_Vent.py`, `EC1_Exploitation.py` → `ec1/neige.py`, `ec1/vent.py`, `ec1/exploitation.py`.
  - `EC3_Element_droit.py` éclaté en `ec3/element_droit/plat.py`, `traction.py`, `compression.py`, `cisaillement.py`, `flexion.py`.
  - `EC3_Assemblage.py` éclaté en `ec3/assemblage/tige.py`, `soudure.py`, `platine.py`.
  - `EC3_Feu.py` → `ec3/feu.py`.
  - `EC5_Element_droit.py` éclaté en `ec5/element_droit/barre.py`, `flexion.py`, `traction.py`, `compression.py`, `cisaillement.py`.
  - `EC5_Assemblage.py` éclaté en `ec5/assemblage/assemblage.py`, `embrevement.py`, `pointe.py`, `agrafe.py`, `boulon.py`, `broche.py`, `tirefond.py`.
  - `EC5_Feu.py` éclaté en `ec5/feu/feu.py`, `flexion_feu.py`, `traction_feu.py`, `compression_feu.py`, `cisaillement_feu.py`.
  - `EC5_BLC.py` → `ec5/blc.py`, `EC5_CVT.py` → `ec5/cvt.py`.
  - `EC8_Sismique.py` → `ec8/sismique.py`.
  - Suppression de tous les anciens fichiers monolithiques.
  - Mise à jour de tous les imports dans les tests et la documentation mkdocs.

### Added (suite refactoring)
- Documentation API complète avec MkDocs-Material + mkdocstrings (déploiement GitHub Pages automatique).
- Job `docs` dans le workflow CI : déploiement automatique sur `gh-pages` après passage des tests.
- Badge "Documentation" dans le README avec lien vers GitHub Pages.
- Section "Documentation" dans le README avec liens vers le guide, la référence API et les normes.
- Module `EC5_BLC.py` : paramètres spécifiques au bois lamellé-collé (EN 1995-1-1).
- Dépendances optionnelles `[docs]` dans `pyproject.toml` (`mkdocs-material`, `mkdocstrings[python]`, `mkdocs-include-markdown-plugin`, `mike`).

## [1.10.0] - 2025

### Changed
- PySide6, PyNiteFEA et pyvista sont désormais des dépendances optionnelles (`pip install "ourocode[full]"`).
- Les messages utilisateur (`print`) convertis en `warnings.warn` dans EC5_Element_droit, EC5_Feu, EC5_Assemblage.
- Import wildcard `from math import *` supprimé dans EC1_Vent.py.

### Fixed
- Suppression des `print` de debug dans EC5_Element_droit, EC1_Vent, EC3_Feu, EC5_Assemblage.
- Correction du shadow de la variable `si` (module forallpeople) dans `objet.py` `_add_synthese_taux_travail`.
- Remplacement du `bare except` par `except ImportError` dans `objet.py`.
- Correction des badges du README (licence, CI, release).

### Added
- CI GitHub Actions : lint (ruff) + tests (pytest) sur push/PR vers main.
- CHANGELOG.md.
- Documentation des dépendances optionnelles dans le README.

## [1.9.0] - 2025

### Added
- Module EC3_Feu : calcul température acier au feu selon EN 1993-1-2.
- Module EC8_Sismique : spectre élastique selon EN 1998-1.
