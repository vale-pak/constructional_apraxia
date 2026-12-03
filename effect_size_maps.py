#!/usr/bin/env python

import sys
import numpy as np
import nibabel as nib

if len(sys.argv) != 5:
    print("Usage: python t_to_effectsize.py <df> <tmap.nii.gz> <out_r.nii.gz> <out_f2.nii.gz>")
    sys.exit(1)

df = float(sys.argv[1])
in_t = sys.argv[2]
out_r = sys.argv[3]
out_f2 = sys.argv[4]

# Load t-map
t_img = nib.load(in_t)
t = t_img.get_fdata().astype(np.float64)

# Partial r: r = t / sqrt(t^2 + df)
den = np.sqrt(t**2 + df)
r = np.divide(t, den, out=np.zeros_like(t), where=den != 0)

# Partial R² and f²
R2 = r**2
one_minus_R2 = 1.0 - R2
f2 = np.divide(R2, one_minus_R2, out=np.zeros_like(R2), where=one_minus_R2 != 0)

# Save maps
r_img = nib.Nifti1Image(r.astype(np.float32), t_img.affine, t_img.header)
f2_img = nib.Nifti1Image(f2.astype(np.float32), t_img.affine, t_img.header)

nib.save(r_img, out_r)
nib.save(f2_img, out_f2)
