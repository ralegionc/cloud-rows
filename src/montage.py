"""Contact sheet of patches: python montage.py CSV IMGDIR OUT.png [ids...]"""
import sys, pandas as pd
from PIL import Image, ImageDraw
def sheet(files, labels, out, ncol=8, s=160):
    nrow = (len(files) + ncol - 1) // ncol
    W = Image.new("RGB", (ncol * s, nrow * (s + 14)), "white")
    d = ImageDraw.Draw(W)
    for i, (f, l) in enumerate(zip(files, labels)):
        im = Image.open(f).convert("RGB").resize((s, s))
        x, y = (i % ncol) * s, (i // ncol) * (s + 14)
        W.paste(im, (x, y + 14)); d.text((x + 2, y), str(l), fill="black")
    W.save(out)
if __name__ == "__main__":
    df = pd.read_csv(sys.argv[1]); df = df[df.status == "ok"].reset_index(drop=True)
    import os
    df.to_csv(sys.argv[3] + ".index.csv")
    for p in range(0, len(df), 48):
        sub = df.iloc[p:p + 48]
        sheet([os.path.join(sys.argv[2], f) for f in sub.file], list(sub.index), f"{sys.argv[3]}_{p//48}.png")
