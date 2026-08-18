"""
Build the permutation-test version of REML_Enrichment_Results.pptx.

Clones the existing deck (to preserve its exact fonts/colors/layout/template)
and, on the forest-plot and comparison slides only:
  - swaps in the newly generated permutation-test images
    (forest_permutation_<biomarker>.png,
     plots/scatter_permutation_signedlogp_<biomarker>.png)
  - updates the slide titles to describe the permutation-based results
Slide 1 (title) and slide 2 (REML methodology) are left untouched.
"""

from pptx import Presentation
from pptx.util import Emu

base_dir = "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/"
src_pptx = base_dir + "REML_Enrichment_Results.pptx"
out_pptx = base_dir + "Permutation_Enrichment_Results.pptx"

biomarkers = ["w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final", "abeta_ratio"]
labels = {
    "w1gfap_final": "GFAP",
    "w1nfl_final": "NfL",
    "w1ptau_final": "p-tau181",
    "w1totaltau_final": "Total tau",
    "abeta_ratio": "Aβ42/Aβ40 ratio",
}

prs = Presentation(src_pptx)


def set_title(slide, text):
    for shape in slide.shapes:
        if shape.name == "TextBox 1" and shape.has_text_frame:
            shape.text_frame.paragraphs[0].runs[0].text = text
            return
    raise RuntimeError("TextBox 1 (title) not found")


def replace_picture(slide, shape_name, new_path):
    for shape in slide.shapes:
        if shape.name == shape_name and shape.shape_type == 13:  # PICTURE
            left, top, width, height = shape.left, shape.top, shape.width, shape.height
            shape._element.getparent().remove(shape._element)
            slide.shapes.add_picture(new_path, left, top, width, height)
            return
    raise RuntimeError(f"{shape_name} (picture) not found")


# --- slides 3-6 (index 2-5): single forest-plot image, one per biomarker ---
forest_slide_biomarkers = biomarkers[:4]  # gfap, nfl, ptau, totaltau
for i, bm in enumerate(forest_slide_biomarkers):
    slide = prs.slides[2 + i]
    set_title(slide, f"Forest Plot (Permutation Test) — {labels[bm]}")
    replace_picture(slide, "Picture 3", base_dir + f"forest_permutation_{bm}.png")

# --- slide 7 (index 6): abeta_ratio two-panel forest plot ---
slide7 = prs.slides[6]
set_title(slide7, "Forest Plot (Permutation Test) — Aβ42/Aβ40 ratio")
replace_picture(slide7, "Picture 5", base_dir + "forest_permutation_abeta_ratio.png")
replace_picture(slide7, "Picture 6", base_dir + "forest_permutation_abeta_ratio_no_island.png")

# --- slides 8-12 (index 7-11): REML vs. permutation-test significance scatter ---
for i, bm in enumerate(biomarkers):
    slide = prs.slides[7 + i]
    set_title(slide, f"REML vs. Permutation Test Comparison — {labels[bm]}")
    replace_picture(slide, "Picture 3", base_dir + f"plots/scatter_permutation_signedlogp_{bm}.png")

prs.save(out_pptx)
print("Wrote", out_pptx)
