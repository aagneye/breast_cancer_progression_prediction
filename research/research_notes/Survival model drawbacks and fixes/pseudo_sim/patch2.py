s = open('sim.py', encoding='utf-8').read()
a = "SD_E, SD_L = np.log(2.04), np.log(1.47)       # log-HR per SD: year 1 / afterwards"
assert s.count(a) == 1
s = s.replace(a, "SCALE = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0\nSD_E, SD_L = SCALE * np.log(2.04), SCALE * np.log(1.47)       # true log-HR per SD: year 1 / afterwards")
open('sim.py', 'w', encoding='utf-8').write(s)
