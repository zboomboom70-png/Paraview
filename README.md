# Transdermal Drug Diffusion - Biomedical Visualization

## Pharmaceutical Background
Transdermal drug delivery offers sustained release and bypasses first-pass metabolism. The stratum corneum is the rate-limiting barrier. This simulation models drug penetration through skin layers.

## Applications
- Transdermal patch design
- Nicotine/hormone/pain patch development
- Cosmetic penetration studies
- Topical medication optimization

## Skin Layers
| Layer | Thickness | Barrier Function |
|-------|-----------|-----------------|
| Stratum Corneum | 20 µm | Major barrier (lipid matrix) |
| Viable Epidermis | 100 µm | Metabolically active |
| Dermis | 1.5 mm | Vascularized, drug absorption |

## Files
- `generate_skin.py` - Python script for diffusion simulation
- `skin_diffusion.vtk` - VTK output with concentration data

## Visualization in ParaView

### View Concentration Gradient:
1. Open `skin_diffusion.vtk` → Apply
2. Apply **Slice** filter (Z-normal, multiple depths)
3. Color by "drug_concentration"
4. Observe steep gradient in stratum corneum

### Layer Structure:
1. Color by "skin_layer"
2. Three distinct zones visible
3. Apply **Contour** at layer boundaries

### Drug Flux Vectors:
1. Apply **Glyph** filter
2. Orient by "drug_flux"
3. Shows penetration and lateral spreading

### Vascular Absorption:
1. Color by "vascular_uptake"
2. Only in dermis (systemic absorption)
3. Target for drug delivery

## Drug Delivery Insights
- **Penetration enhancers** disrupt SC lipid structure
- **Patch size** affects total dose delivered
- **Dermis vasculature** provides systemic distribution

![Preview](preview.png)
