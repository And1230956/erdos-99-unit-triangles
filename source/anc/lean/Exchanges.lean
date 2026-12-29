import Init

/-!
Finite inequalities for the straight boundary exchanges.
Coordinates use S = 100000000. Slopes use M = 30000.
For slope k/M the height in units of 1/(MS) is k*x - M*y.
A lattice offset (u,w) denotes (u/2,w*sqrt(3)/2). In scaled
coordinates it is (p,q*sqrt(3)), with p = S*u/2, q = S*w/2.
-/

namespace BoundaryEdits

abbrev Point := Int × Int
structure Row where
  lo : Nat
  hi : Nat
  width : Nat
  rivals : Nat
  maxU : Nat
  maxW : Nat
  sites : List Point

def S : Int := 100000000
def M : Int := 30000
def square (x : Int) := x*x
def norm2 (p : Point) : Int := square p.1 + square p.2
def diff (x y : Point) : Point := (x.1-y.1, x.2-y.2)

-- Decide x+y*sqrt(3) > 0 by squaring only in branches of known signs.
def positive (x y : Int) : Bool :=
  if y > 0 then decide (x ≥ 0) || decide (3*square y > square x)
  else decide (x > 0) && decide (square x > 3*square y)

def height (k : Nat) (z : Point) : Int := (k:Int)*z.1 - M*z.2

-- The initial bound exceeds all heights of sites with norm < 9S.
def lowest (k : Nat) (P : List Point) : Int :=
  P.foldl (fun t z => min t (height k z)) (20*M*S)

-- For each target z, show that every offset less than one unit away
-- satisfies |u| < maxU+1 and |w| < maxW+1. Here sqrt(3)/2 > 5/6.
def fits (r : Row) (z : Point) : Bool :=
  decide (2*((z.1.natAbs:Int)+S) ≤ ((r.maxU:Int)+1)*S) &&
  decide (6*((z.2.natAbs:Int)+S) ≤ 5*((r.maxW:Int)+1)*S)

def offsets (r : Row) : List Point :=
  (List.range (2*r.maxU+1)).flatMap fun (i : Nat) =>
    (List.range (2*r.maxW+1)).filterMap fun (j : Nat) =>
      let u := (i:Int)-r.maxU
      let w := (j:Int)-r.maxW
      if u % 2 == w % 2 then some (u*50000000, w*50000000)
      else none

def near (o z : Point) : Bool :=
  let p := o.1
  let q := o.2
  let x := z.1
  let y := z.2
  positive (square S - square (x-p) - square y - 3*square q) (2*y*q)

def separated (r : Row) : List Point → Bool
  | [] => true
  | x::xs =>
    fits r x && decide (norm2 x < square (9*S)) &&
    (xs.all fun y =>
      let d := norm2 (diff x y)
      fits r (diff x y) && decide (square S ≤ d) && decide (d < square (11*S))) &&
    separated r xs

def old (r : Row) (o : Point) : Bool :=
  let crosses := fun (k : Nat) =>
    positive ((k:Int)*o.1 - lowest k r.sites + r.width) (-M*o.2)
  (crosses r.lo || crosses r.hi) && r.sites.any (near o)

def rival (r : Row) (o : Point) : Bool :=
  let a := (r.lo:Int)*o.1
  let t := (r.hi:Int)*o.1
  (decide (0 < o.1) || (o.1 == 0 && decide (0 < o.2))) &&
  positive ((r.width:Int) - min a t) (M*o.2) &&
  positive ((r.width:Int) + max a t) (-M*o.2) &&
  r.sites.any fun x => r.sites.any fun y => near o (diff x y)

def checks (r : Row) : Bool :=
  decide (r.lo < r.hi) && decide (r.hi ≤ 17321) &&
  decide (0 < r.width) && decide (1000*(r.width:Int) < 68*M*S) &&
  separated r r.sites &&
  decide (((offsets r).filter (old r)).length < r.sites.length) &&
  decide (((offsets r).filter (rival r)).length ≤ r.rivals) &&
  decide ((2110000 * (r.rivals+1))^2 * (30000^2 + r.hi^2) ≤ r.width^2)

set_option maxHeartbeats 0
set_option maxRecDepth 16384


def row01 : Row := ⟨0, 2496, 190556133171, 2, 5, 2, [
    (-171682761, -24422059),
    (-85028378, -74332172),
    (-10861273, -7255781)]⟩
theorem row01_ok : checks row01 = true := by decide

def row02 : Row := ⟨2496, 5670, 64420649777, 0, 9, 2, [
    (-351631881, -68610287),
    (-252878419, -84350738),
    (-166544354, -33888503),
    (-75649335, -75579072),
    (-6044710, -3779321)]⟩
theorem row02_ok : checks row02 = true := by decide

def row03 : Row := ⟨5670, 5920, 129041389910, 1, 15, 4, [
    (-254564201, -56735995),
    (-193740680, -136742690),
    (-156349476, -37924576),
    (-100000008, -173205067),
    (-65355263, -79398120),
    (3873979, -7236402),
    (76466672, -76013598),
    (118507726, 14719811),
    (176466680, -76013595),
    (218507734, 14719814),
    (276466688, -76013593),
    (311430354, 51670975),
    (366244065, -31967884),
    (409645079, 70482394)]⟩
theorem row03_ok : checks row03 = true := by decide

def row04 : Row := ⟨5920, 6657, 64839707749, 0, 12, 3, [
    (-517320361, -116954878),
    (-428153163, -162223177),
    (-366128596, -83782365),
    (-266239352, -79076304),
    (-173555379, -41530477),
    (-79444333, -75340519),
    (-8132932, -5235654)]⟩
theorem row04_ok : checks row04 = true := by decide

def row05 : Row := ⟨6657, 6998, 64999371221, 0, 22, 5, [
    (-710549362, -167918292),
    (-649999992, -259807607),
    (-610549354, -167918278),
    (-549993343, -258476913),
    (-520332670, -124779532),
    (-427653236, -162336478),
    (-360242535, -88473097),
    (-300000000, -173205072),
    (-260497395, -81338070),
    (-200569101, -161391810),
    (-167432688, -44746242),
    (-100000008, -173205067),
    (-72771370, -76983433),
    (-1277802, -7064398),
    (69111314, -78095193),
    (101972232, 16351415),
    (169111322, -78095191),
    (199495742, 38468524),
    (261549766, -39948948),
    (297030195, 60588114)]⟩
theorem row05_ok : checks row05 = true := by decide

def row06 : Row := ⟨6998, 7237, 65115781788, 0, 14, 4, [
    (71978089, 10952394),
    (150424609, -70963519),
    (169267402, 34077947),
    (249999992, -86602527),
    (266794599, 11977100),
    (343945660, 75598758),
    (417658119, 8023061),
    (453079135, 101539654),
    (517658127, 8023063),
    (550368448, 124665207),
    (610626370, 44859289),
    (648137484, 147904789)]⟩
theorem row06_ok : checks row06 = true := by decide

def row07 : Row := ⟨7237, 7701, 130704607048, 1, 14, 4, [
    (-621589644, -163928253),
    (-552007446, -235749694),
    (-524599353, -139579022),
    (-450000008, -259807607),
    (-427245387, -162430871),
    (-352228923, -96305749),
    (-278615449, -163989263),
    (-245699639, -69561773),
    (-178615441, -163989261),
    (-148709348, -45212542),
    (-87001678, -123902854),
    (-49714840, -31067256)]⟩
theorem row07_ok : checks row07 = true := by decide

def row08 : Row := ⟨7701, 8402, 65735681212, 0, 7, 3, [
    (-269995788, -77812477),
    (-201217314, -155132221),
    (-173676122, -50932680),
    (-100000008, -173205067),
    (-76848739, -75921870),
    (-6953031, -4405497)]⟩
theorem row08_ok : checks row08 = true := by decide

def row09 : Row := ⟨8402, 8530, 65809032837, 0, 11, 3, [
    (-268095803, -78431013),
    (-201128596, -152696718),
    (-171776137, -51551217),
    (-100000000, -173205072),
    (-74913368, -76402889),
    (5392, -171305804),
    (-4916179, -4985839),
    (58725434, -82120440),
    (91403487, 21893958),
    (155045100, -55240644),
    (187723154, 48773754)]⟩
theorem row09_ok : checks row09 = true := by decide

def row10 : Row := ⟨8530, 8938, 132099336416, 1, 13, 4, [
    (-589624509, -180090611),
    (-515931343, -247687348),
    (-490411762, -150998400),
    (-415931335, -247687347),
    (-394452194, -122860121),
    (-328922683, -198397429),
    (-296300646, -103612914),
    (-214941628, -166152771),
    (-203317742, -66813657),
    (-102120795, -172014776),
    (-103399349, -70853238),
    (-21484769, -13494671)]⟩
theorem row10_ok : checks row10 = true := by decide

def row11 : Row := ⟨8938, 9298, 66270555519, 0, 16, 4, [
    (-521664242, -163906180),
    (-449546616, -234480258),
    (-426081213, -134514239),
    (-350000008, -259807607),
    (-329890101, -161850508),
    (-265678161, -85190034),
    (-209909902, -168195473),
    (-170095132, -55798094),
    (-100000000, -173205072),
    (-72388695, -77092547),
    (-22422, -168230132),
    (-3528503, -4578578),
    (60636387, -81278439),
    (92054526, 24813362),
    (156219416, -51886498),
    (189383563, 49716619)]⟩
theorem row11_ok : checks row11 = true := by decide

def row12 : Row := ⟨9298, 9523, 66412649005, 0, 18, 5, [
    (-837741361, -268155043),
    (-762277616, -333769255),
    (-738105670, -236734629),
    (-662277608, -333769254),
    (-642735450, -206659345),
    (-576626042, -282157136),
    (-544603038, -187423146),
    (-467955445, -251650462),
    (-453188239, -146885064),
    (-350000008, -259807607),
    (-354037365, -159889134),
    (-280283211, -92358945),
    (-213399973, -166700280),
    (-184912991, -62283660),
    (-100000008, -173205067),
    (-85630668, -74242833),
    (-11169431, -7493108)]⟩
theorem row12_ok : checks row12 = true := by decide

def row13 : Row := ⟨9523, 10125, 66807932270, 0, 11, 3, [
    (-41917354, -16984303),
    (49999984, -86602522),
    (53373803, 13340557),
    (149999992, -86602527),
    (153373811, 13340552),
    (234981875, 71134371),
    (310054118, 5072582),
    (333139496, 102371436),
    (405860086, 33729486),
    (428441919, 132699882)]⟩
theorem row13_ok : checks row13 = true := by decide

def row14 : Row := ⟨10125, 10678, 201570467373, 2, 16, 5, [
    (70608124, 11250959),
    (149999996, -86457932),
    (170608120, 11395568),
    (249999992, -86602527),
    (249298852, 73102851),
    (327555525, 10846159),
    (350578639, 108159770),
    (427555533, 10846161),
    (448473187, 128572002),
    (516939105, 55685651),
    (538038646, 173047054),
    (649960421, 86625392),
    (637220770, 185810593),
    (749960429, 86625387),
    (723069786, 237093611)]⟩
theorem row14_ok : checks row14 = true := by decide

def row15 : Row := ⟨10678, 11926, 68118351787, 0, 5, 2, [
    (-182368724, -74771621),
    (-82368684, -74771628),
    (-9531562, -6253296)]⟩
theorem row15_ok : checks row15 = true := by decide

def row16 : Row := ⟨11926, 12818, 68835855731, 0, 13, 4, [
    (-173523178, -76773861),
    (-100000000, -173121874),
    (-73523178, -76690654),
    (-1756482, -7051956),
    (68374482, -78337656),
    (90901148, 30558749),
    (161081247, -40848228),
    (187731849, 55535114),
    (287773276, 5988944),
    (274576005, 105114302),
    (387745548, 8344075),
    (367233636, 142725007)]⟩
theorem row16_ok : checks row16 = true := by decide

def row17 : Row := ⟨12818, 13080, 138109865854, 1, 17, 4, [
    (52542407, 15901276),
    (152510270, 13365956),
    (219891154, 87256539),
    (299999992, 14),
    (319299334, 98120027),
    (395961114, 162330409),
    (470354025, 95504543),
    (487948234, 201552485),
    (562341146, 134726619),
    (583017588, 232565703),
    (697809371, 174433435),
    (671215229, 279695075),
    (765439417, 313188420)]⟩
theorem row17_ok : checks row17 = true := by decide

def row18 : Row := ⟨13080, 13265, 138423733772, 1, 16, 6, [
    (-743199077, -333244225),
    (-650000000, -432972640),
    (-643199077, -333204163),
    (-575746534, -259378991),
    (-500000008, -346410148),
    (-476258876, -249269218),
    (-401715068, -182611718),
    (-328284456, -250493577),
    (-310221084, -142252674),
    (-236790471, -210134533),
    (-214677469, -112598318),
    (-119271239, -164645942),
    (-128378181, -62039688),
    (-33252692, -31191440)]⟩
theorem row18_ok : checks row18 = true := by decide

def row19 : Row := ⟨13265, 13447, 69368052992, 0, 11, 3, [
    (-351383528, -159817152),
    (-251383488, -159817152),
    (-184795294, -85211385),
    (-85394817, -74277346),
    (-11048442, -7399663),
    (99999960, 70)]⟩
theorem row19_ok : checks row19 = true := by decide

def row20 : Row := ⟨13447, 13581, 69484179336, 0, 14, 5, [
    (-347924927, -159829145),
    (-250000000, -259767621),
    (-247924927, -159789145),
    (-181444550, -85087330),
    (-100000008, -173205067),
    (-81970577, -74843788),
    (-8214804, -7315367),
    (57514393, -82678981),
    (83013073, 33641635),
    (154309127, -57563627),
    (182906370, 38260166),
    (278869342, 9891154),
    (252737304, 109839788)]⟩
theorem row20_ok : checks row20 = true := by decide

def row21 : Row := ⟨13581, 14044, 69892740728, 0, 12, 3, [
    (31504062, 11672084),
    (122624402, 52867780),
    (210588249, 5303474),
    (232986623, 102762770),
    (306189662, 34635561),
    (328571110, 132149968),
    (449989656, 90430596),
    (413775530, 184497812),
    (508194983, 217436747)]⟩
theorem row21_ok : checks row21 = true := by decide

def row22 : Row := ⟨14044, 16836, 72586787600, 0, 10, 3, [
    (29449046, 11262979),
    (120011300, 53671466),
    (206472328, 3427140),
    (223239933, 102011363),
    (303681928, 26885511),
    (320449533, 125469734),
    (400712119, 185118027)]⟩
theorem row22_ok : checks row22 = true := by decide

def row23 : Row := ⟨16836, 17321, 146186126132, 1, 4, 1, [
    (32000000, 12000000),
    (121000000, 62000000)]⟩
theorem row23_ok : checks row23 = true := by decide

def certificate := [
    row01,
    row02,
    row03,
    row04,
    row05,
    row06,
    row07,
    row08,
    row09,
    row10,
    row11,
    row12,
    row13,
    row14,
    row15,
    row16,
    row17,
    row18,
    row19,
    row20,
    row21,
    row22,
    row23]

def tilesFrom : Nat → List Row → Bool
  | k, [] => (k == 17321) && decide (3*k*k ≥ 30000*30000)
  | k, r :: rest => (k == r.lo) && tilesFrom r.hi rest

def totalSites (rs : List Row) := rs.foldl (fun n r => n + r.sites.length) 0

def everyRow : List Row → Prop
  | [] => True
  | r :: rest => checks r = true ∧ everyRow rest

theorem everyRow_spec (rs : List Row) (h : everyRow rs) :
    ∀ r ∈ rs, checks r = true := by
  induction rs with
  | nil => intro r hr; cases hr
  | cons a rest ih =>
    change checks a = true ∧ everyRow rest at h
    intro r hr
    cases hr with
    | head => exact h.left
    | tail _ hmem => exact ih h.right _ hmem

theorem verified :
    certificate.length = 23 ∧ totalSites certificate = 239 ∧
    tilesFrom 0 certificate = true ∧ (∀ r ∈ certificate, checks r = true) := by
  refine ⟨by decide, by decide, by decide, everyRow_spec certificate ?_⟩
  exact ⟨row01_ok, row02_ok, row03_ok, row04_ok, row05_ok,
         row06_ok, row07_ok, row08_ok, row09_ok, row10_ok,
         row11_ok, row12_ok, row13_ok, row14_ok, row15_ok,
         row16_ok, row17_ok, row18_ok, row19_ok, row20_ok,
         row21_ok, row22_ok, row23_ok, True.intro⟩

#print axioms verified

end BoundaryEdits
