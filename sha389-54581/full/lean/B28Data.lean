/-! Data for B28Cert.lean, written by research/millennium/bsd/full/code/b28_table.py (generated, do not edit). -/
namespace QV.BSD.Sha389

/-- (p, T_2 mod p, r0 = first coordinate of Reg_gamma mod p) at the 17 odd supersingular p < 48,859. -/
def ssData : List (Nat × Nat × Nat) := [
  (107, 86, 43),
  (599, 543, 571),
  (1049, 202, 101),
  (2957, 410, 205),
  (6661, 2995, 4828),
  (8263, 4734, 2367),
  (9397, 2793, 6095),
  (9551, 7293, 8422),
  (14633, 6160, 3080),
  (15101, 10659, 12880),
  (28591, 11819, 20205),
  (30671, 27601, 29136),
  (30869, 21765, 26317),
  (31799, 2925, 17362),
  (34781, 7841, 21311),
  (36263, 20930, 10465),
  (45161, 42247, 43704)]

/-- (p, a_p, T_0, T_1, T_2) at the ordinary p = 48,859. -/
def ordData : Nat × Nat × Nat × Nat × Nat := (48859, 96, 0, 0, 8371)

/-- the odd supersingular primes < 48,859 by the table builder's own numpy point count. -/
def ssOwnCount : List Nat := [107, 599, 1049, 2957, 6661, 8263, 9397, 9551, 14633, 15101, 28591, 30671, 30869, 31799, 34781, 36263, 45161]

end QV.BSD.Sha389
