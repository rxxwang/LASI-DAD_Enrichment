"""
Update all_biomarkers_permutation_enrichment.pptx in place with the latest
plots and methodology text, after two changes made upstream:
  1. permutation_test_summary.R: CI is now an analytic back-calculation from
     beta_obs + the permutation p-value (not the null distribution's shape).
     beta_obs and p_perm themselves are unchanged, so all the on-slide
     numbers (beta, p, FDR, "N SIGNIFICANT" badges, the summary table, the
     abeta_ratio p-value/CI range callout) are still accurate and untouched.
  2. permutation_beta_scatter.R: the scatterplot's y-axis now uses
     sign(beta_obs) instead of sign(beta_perm_mean), matching the x-axis, so
     every point is concordant by construction and the plots no longer use
     Concordant/Discordant color coding.

This script only (a) re-embeds the current PNGs in place of the stale ones
and (b) fixes slide 2's methodology text/legend to match change #2.
"""

from pptx import Presentation

enrich_dir = "/net/orion/skardia_lab/clubhouse/research/projects/LASI/morrison_lab/20260519_Enrichment/"
pptx_path = enrich_dir + "all_biomarkers_permutation_enrichment.pptx"

biomarkers = ["abeta_ratio", "w1gfap_final", "w1nfl_final", "w1ptau_final", "w1totaltau_final"]

prs = Presentation(pptx_path)


def replace_picture(slide, shape_name, new_path):
    for shape in list(slide.shapes):
        if shape.name == shape_name and shape.shape_type == 13:  # PICTURE
            left, top, width, height = shape.left, shape.top, shape.width, shape.height
            shape._element.getparent().remove(shape._element)
            slide.shapes.add_picture(new_path, left, top, width, height)
            return
    raise RuntimeError(f"{shape_name} not found")


def set_text(slide, shape_name, text, run_index=0):
    for shape in slide.shapes:
        if shape.name == shape_name and shape.has_text_frame:
            shape.text_frame.paragraphs[0].runs[run_index].text = text
            return
    raise RuntimeError(f"{shape_name} not found")


# --- slide 3: combined overview scatter (all 5 biomarkers, faceted) ---
replace_picture(prs.slides[2], "Picture 4", enrich_dir + "plots/scatter_permutation_signedlogp_combined.png")

# --- slides 4-8: per-biomarker scatter (Picture 6) + forest plot (Picture 8) ---
for i, bm in enumerate(biomarkers):
    slide = prs.slides[3 + i]
    replace_picture(slide, "Picture 6", enrich_dir + f"plots/scatter_permutation_signedlogp_{bm}.png")
    replace_picture(slide, "Picture 8", enrich_dir + f"forest_permutation_{bm}.png")

# --- slide 9: abeta_ratio forest plot with Island removed ---
replace_picture(prs.slides[8], "Picture 4", enrich_dir + "forest_permutation_abeta_ratio_no_island.png")

# --- slide 2: fix methodology text for the y-axis / legend rows ---
slide2 = prs.slides[1]

# y-axis now uses sign(beta_obs), matching x -- not sign(mean null beta)
set_text(slide2, "TextBox 9", "sign(V1 − V0) × −log10(p_perm) from 1,000 label-shuffled permutations")

# row 3 (was "Concordant (blue)" / agreement description): repurpose as a
# note that x and y always share sign by construction, since color coding
# no longer exists in the plots.
set_text(slide2, "TextBox 11", "Note")
set_text(slide2, "TextBox 12",
         "x and y always share sign(V1 − V0) — same observed effect, different significance method, so no color coding is used")

# row 4 (was "Discordant (red)" / disagreement description): repurpose to
# carry the old row 5's "Forest plots" content, then delete row 5.
set_text(slide2, "TextBox 14", "Forest plots")
set_text(slide2, "TextBox 15", "show observed V1 − V0 effect size, permutation p-value, and FDR per CpG context")

for shape in list(slide2.shapes):
    if shape.name in ("Rectangle 16", "TextBox 17", "TextBox 18"):
        shape._element.getparent().remove(shape._element)

prs.save(pptx_path)
print("Updated", pptx_path)
