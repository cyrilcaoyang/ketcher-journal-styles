"""The picture in docs/KETCHER_GAPS.md: a .ket file on Ketcher's own canvas, above the same figure drawn by kjs.

    kjs draw docs/images/gaps/ketcher_canvas.json -o /tmp/k/canvas.ket --formats ket,png --dpi 300
    node tools/open_in_ketcher.mjs <playwright> <ketcher> /tmp/k settings.json /tmp/k/canvas.ket
    python tools/ketcher_canvas.py /tmp/k/canvas.ket.png /tmp/k/canvas.png docs/images/gaps/ketcher_canvas.png
"""
import sys

from PIL import Image, ImageChops, ImageDraw, ImageFont

from kjs.text import FONT_DIR


def trim(im):
    back = Image.new('RGB', im.size, im.getpixel((5, 5)))
    return im.crop(ImageChops.difference(im, back).convert('L').point(lambda v: 255 if v > 12 else 0).getbbox())


def main(screen, ours, out, w=1500):
    k = trim(Image.open(screen).convert('RGB').crop((50, 45, 1645, 850)))            # without Ketcher's toolbars
    o = trim(Image.open(ours).convert('RGB'))
    k, o = (i.resize((w, round(i.height * w / i.width)), Image.LANCZOS) for i in (k, o))
    s = Image.new('RGB', (w + 40, k.height + o.height + 130), 'white')
    d, f = ImageDraw.Draw(s), ImageFont.truetype(str(FONT_DIR / 'LiberationSans-Regular.ttf'), 28)
    d.text((20, 8), 'The .ket file in Ketcher 3.21.0, settings from kjs ketcher-settings acs', fill='#666666', font=f)
    s.paste(k, (20, 50))
    d.text((20, k.height + 68), 'kjs, style acs', fill='#666666', font=f)
    s.paste(o, (20, k.height + 112))
    s.save(out, optimize=True)


if __name__ == '__main__':
    main(*sys.argv[1:4])
