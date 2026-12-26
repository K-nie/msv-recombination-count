import sys, io, glob, os
from PIL import Image, ImageCms, features
print("Pillow", Image.__version__, "littlecms", features.version("littlecms2"))
srgb = ImageCms.createProfile("sRGB")
srgb_bytes = ImageCms.ImageCmsProfile(srgb).tobytes()
for f in sorted(glob.glob("figures/final_v3/*_final.png")):
    im = Image.open(f); icc = im.info.get("icc_profile")
    src = ImageCms.ImageCmsProfile(io.BytesIO(icc)); desc = ImageCms.getProfileDescription(src).strip()
    a = im.getchannel("A") if im.mode == "RGBA" else None
    rgb = ImageCms.profileToProfile(im.convert("RGB"), src, srgb, renderingIntent=ImageCms.Intent.RELATIVE_COLORIMETRIC, outputMode="RGB")
    if a is not None: rgb.putalpha(a)
    out = f.replace("_final.png", "_final_srgb.png")
    rgb.save(out, dpi=(400, 400), icc_profile=srgb_bytes)
    print(os.path.basename(f), im.mode, im.size, "src profile:", desc, "->", os.path.basename(out))
