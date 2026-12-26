import numpy as np
from PIL import Image
D="figures/final_v3/"
for c in ["signature_exact","bp_bin_50nt"]:
    a=np.array(Image.open(D+f"fig5_breakpoints_{c}_final.png").convert("RGB")); b=np.array(Image.open(D+f"fig5_breakpoints_{c}_final_srgb.png").convert("RGB"))
    m=(a==[0x36,0x62,0x99]).all(-1); v,n=np.unique(b[m].reshape(-1,3),axis=0,return_counts=True)
    print(c,"stored #366299 px:",int(m.sum()),"-> sRGB:",[('#%02X%02X%02X'%tuple(x),int(k)) for x,k in zip(v,n)])
    print(c,"#4477AA px in srgb copy:",int((b==[0x44,0x77,0xAA]).all(-1).sum()))
# unchanged-figure pixel checks vs final_v2
for f in ["fig1_phylogeny","fig2_occupancy_signature_exact","fig2_occupancy_bp_bin_50nt"]:
    a=np.array(Image.open(D+f+"_final.png")); b=np.array(Image.open("figures/final_v2/"+f+"_final.png"))
    print(f,"vs final_v2: same size",a.shape==b.shape,"pixel-identical",a.shape==b.shape and bool((a==b).all()))
