"""
Kidney Filtration - Biomedical ParaView Visualization
Models glomerular filtration and tubular reabsorption in a nephron.
Simulates concentration gradients and fluid dynamics.
Author: Stacey Blakeney
"""
import math

filename = "nephron_filtration.vtk"

# Nephron geometry (simplified tubular model)
# Glomerulus → Proximal tubule → Loop of Henle → Distal tubule
total_length = 4.0  # cm (compressed scale)
tubule_radius = 0.05  # cm

nx, ny, nz = 12, 12, 50

with open(filename, "w") as f:
    f.write("# vtk DataFile Version 2.0\n")
    f.write("Nephron Filtration - Renal Physiology\n")
    f.write("ASCII\n")
    f.write("DATASET STRUCTURED_POINTS\n")
    f.write(f"DIMENSIONS {nx} {ny} {nz}\n")
    f.write(f"ORIGIN -0.15 -0.15 0\n")
    f.write(f"SPACING 0.025 0.025 {total_length/(nz-1):.4f}\n")
    
    total_points = nx * ny * nz
    f.write(f"POINT_DATA {total_points}\n")
    
    # Segment boundaries (fraction of total length)
    glomerulus_end = 0.1
    proximal_end = 0.4
    loop_bottom = 0.6
    distal_end = 0.85
    
    # Sodium concentration (mM)
    f.write("SCALARS sodium_concentration float\n")
    f.write("LOOKUP_TABLE default\n")
    
    for k in range(nz):
        z_frac = k / (nz - 1)
        z = z_frac * total_length
        
        for j in range(ny):
            y = -0.15 + j * 0.025
            for i in range(nx):
                x = -0.15 + i * 0.025
                r = math.sqrt(x**2 + y**2)
                
                if r < tubule_radius * 2:
                    # Plasma Na+ = 140 mM
                    if z_frac < glomerulus_end:
                        na = 140  # Filtrate same as plasma
                    elif z_frac < proximal_end:
                        # 65% reabsorbed in proximal tubule
                        progress = (z_frac - glomerulus_end) / (proximal_end - glomerulus_end)
                        na = 140 * (1 - 0.5 * progress)
                    elif z_frac < loop_bottom:
                        # Loop of Henle - concentration increases (countercurrent)
                        progress = (z_frac - proximal_end) / (loop_bottom - proximal_end)
                        na = 70 + 200 * progress  # Hyperosmotic
                    elif z_frac < distal_end:
                        # Ascending loop - Na pumped out, becomes dilute
                        progress = (z_frac - loop_bottom) / (distal_end - loop_bottom)
                        na = 270 - 220 * progress
                    else:
                        # Collecting duct - fine tuning
                        na = 50 + 20 * (1 - z_frac)
                else:
                    na = 0
                
                f.write(f"{na:.1f}\n")
    
    # Glucose concentration (reabsorption in proximal tubule)
    f.write("SCALARS glucose_concentration float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z_frac = k / (nz - 1)
        
        for j in range(ny):
            for i in range(nx):
                x = -0.15 + i * 0.025
                y = -0.15 + j * 0.025
                r = math.sqrt(x**2 + y**2)
                
                if r < tubule_radius * 2:
                    if z_frac < glomerulus_end:
                        glucose = 100  # mg/dL (normal plasma)
                    elif z_frac < proximal_end:
                        # Complete reabsorption in proximal tubule
                        progress = (z_frac - glomerulus_end) / (proximal_end - glomerulus_end)
                        glucose = 100 * (1 - progress)**3
                    else:
                        glucose = 0  # None in urine (normally)
                else:
                    glucose = 0
                
                f.write(f"{glucose:.1f}\n")
    
    # Fluid flow rate (decreases along nephron)
    f.write("SCALARS flow_rate float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z_frac = k / (nz - 1)
        
        for j in range(ny):
            for i in range(nx):
                x = -0.15 + i * 0.025
                y = -0.15 + j * 0.025
                r = math.sqrt(x**2 + y**2)
                
                if r < tubule_radius * 2:
                    # GFR = 125 mL/min, urine = ~1 mL/min
                    # 99% reabsorbed
                    if z_frac < glomerulus_end:
                        flow = 125
                    else:
                        # Exponential decrease
                        flow = 125 * math.exp(-4 * z_frac) + 1
                else:
                    flow = 0
                
                f.write(f"{flow:.2f}\n")
    
    # Osmolarity (mOsm/L)
    f.write("SCALARS osmolarity float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z_frac = k / (nz - 1)
        
        for j in range(ny):
            for i in range(nx):
                x = -0.15 + i * 0.025
                y = -0.15 + j * 0.025
                r = math.sqrt(x**2 + y**2)
                
                if r < tubule_radius * 2:
                    if z_frac < glomerulus_end:
                        osm = 300  # Isosmotic
                    elif z_frac < proximal_end:
                        osm = 300  # Remains isosmotic
                    elif z_frac < loop_bottom:
                        # Descending loop - hyperosmotic
                        progress = (z_frac - proximal_end) / (loop_bottom - proximal_end)
                        osm = 300 + 900 * progress
                    elif z_frac < distal_end:
                        # Ascending loop - hypoosmotic
                        progress = (z_frac - loop_bottom) / (distal_end - loop_bottom)
                        osm = 1200 - 1100 * progress
                    else:
                        osm = 100 + 200 * (z_frac - distal_end) / (1 - distal_end)
                else:
                    osm = 0
                
                f.write(f"{osm:.0f}\n")
    
    # Nephron segment ID
    f.write("SCALARS segment_id int\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z_frac = k / (nz - 1)
        
        if z_frac < glomerulus_end:
            seg = 1  # Glomerulus
        elif z_frac < proximal_end:
            seg = 2  # Proximal tubule
        elif z_frac < loop_bottom:
            seg = 3  # Descending loop
        elif z_frac < distal_end:
            seg = 4  # Ascending loop
        else:
            seg = 5  # Collecting duct
        
        for j in range(ny):
            for i in range(nx):
                x = -0.15 + i * 0.025
                y = -0.15 + j * 0.025
                r = math.sqrt(x**2 + y**2)
                
                if r < tubule_radius * 2:
                    f.write(f"{seg}\n")
                else:
                    f.write("0\n")

print(f"Generated {filename} with {total_points} points")
print("Model: Nephron with filtration and reabsorption")
print("Features: Na+, Glucose, Flow rate, Osmolarity")
