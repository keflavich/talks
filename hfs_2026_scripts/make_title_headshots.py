"""Square headshot crops for the title-slide student build (hfs_extreme_2026.html, slide 0-title, step /1).

(2026-12-03) Adam: "add a build to the title page that shows photos of all the students (nazar, savannah, aden, taehwa)".
Sources are the photos other decks already use (unchanged); outputs are new files in assets/hfs_builds/people/.
Crop = (center x, center y, side), as fractions of the source width, centered on the face.
Aden Dawson: no photo in the repo yet; add an entry here when there is one.
"""
import os
from PIL import Image, ImageOps

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
OUT = os.path.join(ROOT, 'assets', 'hfs_builds', 'people')
SIZE = 360

PEOPLE = {
    'budaiev': ('assets/Nazar/Nazar_Budaiev_cropped.jpg', (0.46, 0.47, 0.86)),
    'yoo': ('assets/Taehwa/taehwa_yoo_f2022_uf_astro.jpeg', (0.54, 0.47, 0.66)),
    'gramze': ('assets/Savannah/SavannahGramze.jpeg', (0.55, 0.66, 0.80)),
}


def crop(src, cx, cy, side):
    im = ImageOps.exif_transpose(Image.open(os.path.join(ROOT, src))).convert('RGB')
    w, h = im.size
    s = side * w
    x0 = min(max(cx * w - s / 2, 0), w - s)
    y0 = min(max(cy * w - s / 2, 0), h - s)
    return im.crop((round(x0), round(y0), round(x0 + s), round(y0 + s))).resize((SIZE, SIZE), Image.LANCZOS)


if __name__ == '__main__':
    os.makedirs(OUT, exist_ok=True)
    for name, (src, (cx, cy, side)) in PEOPLE.items():
        fn = os.path.join(OUT, f'ttl_{name}.jpg')
        crop(src, cx, cy, side).save(fn, quality=88)
        print(fn)
