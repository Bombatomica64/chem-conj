"""Fail unless the C enumerator's counts equal OEIS A001207 (fixed polyhexes) and A018190 (benzenoids)."""
import json, sys
A001207 = [1, 3, 11, 44, 186, 814, 3652, 16689, 77359, 362671, 1716033, 8182213, 39267086, 189492795,
           918837374, 4474080844, 21866153748, 107217298977, 527266673134, 2599804551168]
A018190 = [1, 1, 3, 7, 22, 81, 331, 1435, 6505, 30086, 141229, 669584, 3198256, 15367577, 74207910,
           359863778, 1751594643, 8553649747, 41892642772, 205714411986]
c = json.load(open(sys.argv[1]))
bad = [h for h in c if c[h]["fixed_polyhexes"] != A001207[int(h) - 1] or c[h]["benzenoids"] != A018190[int(h) - 1]]
print(f"OEIS check h=1..{max(map(int, c))}: {'OK' if not bad else 'MISMATCH at h=' + ','.join(bad)}")
sys.exit(1 if bad else 0)
