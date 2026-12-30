"""Draws icon.png and icon.ico: a small mass spectrum with one matched peak."""
from pathlib import Path

from PIL import Image, ImageDraw

image = Image.new("RGBA", (256, 256))
draw = ImageDraw.Draw(image)
draw.rounded_rectangle((4, 4, 252, 252), 48, fill="#12355b")
for x, height, colour in ((56, 60, "#9ec5e8"), (92, 110, "#9ec5e8"), (136, 160, "#ffb000"), (172, 80, "#9ec5e8"),
                          (204, 40, "#9ec5e8")):
    draw.rounded_rectangle((x - 9, 206 - height, x + 9, 206), 5, fill=colour)
draw.rounded_rectangle((36, 206, 224, 216), 4, fill="white")
folder = Path(__file__).resolve().parent
image.resize((64, 64), Image.LANCZOS).save(folder / "icon.png")
image.save(folder / "icon.ico", sizes=[(16, 16), (24, 24), (32, 32), (48, 48), (64, 64), (128, 128), (256, 256)])
