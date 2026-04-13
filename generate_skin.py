"""
Transdermal Drug Diffusion - Biomedical ParaView Visualization
Models drug penetration through skin layers (stratum corneum, epidermis, dermis).
Simulates concentration gradients and absorption kinetics.
Author: Stacey Blakeney
"""
import math

filename = "skin_diffusion.vtk"

# Skin layer thicknesses
stratum_corneum = 0.02   # mm (20 µm) - barrier layer
epidermis = 0.1          # mm (100 µm)
dermis = 1.5             # mm - vascularized
total_thickness = stratum_corneum + epidermis + dermis

nx, ny, nz = 25, 25, 35

# Patch dimensions
patch_radius = 0.4  # cm

with open(filename, "w") as f:
    f.write("# vtk DataFile Version 2.0\n")
    f.write("Transdermal Drug Diffusion\n")
    f.write("ASCII\n")
    f.write("DATASET STRUCTURED_POINTS\n")
    f.write(f"DIMENSIONS {nx} {ny} {nz}\n")
    f.write(f"ORIGIN -0.5 -0.5 0\n")
    f.write(f"SPACING 0.04 0.04 {total_thickness/(nz-1):.6f}\n")
    
    total_points = nx * ny * nz
    f.write(f"POINT_DATA {total_points}\n")
    
    # Drug concentration (arbitrary units, normalized)
    f.write("SCALARS drug_concentration float\n")
    f.write("LOOKUP_TABLE default\n")
    
    concentrations = []
    for k in range(nz):
        z = k * total_thickness / (nz - 1)
        
        # Determine skin layer
        if z < stratum_corneum:
            layer = "sc"
            layer_frac = z / stratum_corneum
        elif z < stratum_corneum + epidermis:
            layer = "epi"
            layer_frac = (z - stratum_corneum) / epidermis
        else:
            layer = "dermis"
            layer_frac = (z - stratum_corneum - epidermis) / dermis
        
        for j in range(ny):
            y = -0.5 + j * 0.04
            for i in range(nx):
                x = -0.5 + i * 0.04
                
                # Distance from patch center
                r = math.sqrt(x**2 + y**2)
                
                # Drug only under patch
                if r < patch_radius:
                    radial_factor = math.exp(-(r / patch_radius)**2)
                    
                    if layer == "sc":
                        # Stratum corneum - major barrier, steep gradient
                        conc = 100 * (1 - layer_frac * 0.7) * radial_factor
                    elif layer == "epi":
                        # Epidermis - moderate diffusion
                        conc = 30 * (1 - layer_frac * 0.5) * radial_factor
                    else:
                        # Dermis - drug absorbed into blood vessels
                        conc = 15 * math.exp(-layer_frac * 2) * radial_factor
                else:
                    # Lateral diffusion (limited)
                    lateral = math.exp(-((r - patch_radius) * 5)**2)
                    if z < stratum_corneum + epidermis:
                        conc = 5 * lateral * (1 - z / total_thickness)
                    else:
                        conc = 0
                
                concentrations.append(conc)
                f.write(f"{conc:.3f}\n")
    
    # Skin layer ID
    f.write("SCALARS skin_layer int\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * total_thickness / (nz - 1)
        
        if z < stratum_corneum:
            layer_id = 1
        elif z < stratum_corneum + epidermis:
            layer_id = 2
        else:
            layer_id = 3
        
        for j in range(ny):
            for i in range(nx):
                f.write(f"{layer_id}\n")
    
    # Diffusion coefficient (varies by layer)
    f.write("SCALARS diffusion_coefficient float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * total_thickness / (nz - 1)
        
        if z < stratum_corneum:
            D = 1e-10  # Very low in SC (barrier)
        elif z < stratum_corneum + epidermis:
            D = 1e-8   # Higher in viable epidermis
        else:
            D = 1e-6   # Highest in dermis
        
        for j in range(ny):
            for i in range(nx):
                f.write(f"{D:.2e}\n")
    
    # Flux vector (drug movement direction)
    f.write("VECTORS drug_flux float\n")
    for k in range(nz):
        z = k * total_thickness / (nz - 1)
        
        for j in range(ny):
            y = -0.5 + j * 0.04
            for i in range(nx):
                x = -0.5 + i * 0.04
                
                r = math.sqrt(x**2 + y**2)
                idx = k * ny * nx + j * nx + i
                conc = concentrations[idx]
                
                if conc > 1:
                    # Primary flux is downward (into skin)
                    fz = -0.1 * conc / 100
                    
                    # Lateral spreading
                    if r > 0.01:
                        fx = 0.02 * conc / 100 * x / r
                        fy = 0.02 * conc / 100 * y / r
                    else:
                        fx, fy = 0, 0
                else:
                    fx, fy, fz = 0, 0, 0
                
                f.write(f"{fx:.5f} {fy:.5f} {fz:.5f}\n")
    
    # Blood vessel absorption (in dermis)
    f.write("SCALARS vascular_uptake float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * total_thickness / (nz - 1)
        
        for j in range(ny):
            for i in range(nx):
                idx = k * ny * nx + j * nx + i
                
                if z > stratum_corneum + epidermis:
                    # Uptake proportional to local concentration
                    uptake = concentrations[idx] * 0.1
                else:
                    uptake = 0
                
                f.write(f"{uptake:.3f}\n")

print(f"Generated {filename} with {total_points} points")
print("Model: Transdermal drug delivery patch")
print("Features: Drug concentration, Layer structure, Flux, Vascular uptake")
