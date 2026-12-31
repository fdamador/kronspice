"""contact sheet of stills: python sheet.py out.png a.png b.png ..."""
import sys
from PIL import Image
im = [Image.open(p).convert("RGB").resize((960, 540), 1) for p in sys.argv[2:]]; n = (len(im) + 1) // 2
s = Image.new("RGB", (1930, 550 * n), (255, 0, 0))
for k, i in enumerate(im): s.paste(i, (k % 2 * 970, k // 2 * 550))
s.save(sys.argv[1])
