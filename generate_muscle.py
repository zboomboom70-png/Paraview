"""
Muscle Fiber Contraction - Biomedical ParaView Visualization
Models sarcomere dynamics during muscle contraction.
Simulates calcium release, cross-bridge cycling, and force generation.
Author: Stacey Blakeney
"""
import math

filename = "muscle_fiber.vtk"

# Muscle fiber dimensions
fiber_length = 100   # µm (one sarcomere ~2.5 µm)
fiber_radius = 25    # µm
num_sarcomeres = 40

sarcomere_length = fiber_length / num_sarcomeres

nx, ny, nz = 15, 15, 80

with open(filename, "w") as f:
    f.write("# vtk DataFile Version 2.0\n")
    f.write("Muscle Fiber - Sarcomere Dynamics\n")
    f.write("ASCII\n")
    f.write("DATASET STRUCTURED_POINTS\n")
    f.write(f"DIMENSIONS {nx} {ny} {nz}\n")
    f.write(f"ORIGIN -30 -30 0\n")
    f.write(f"SPACING 4 4 {fiber_length/(nz-1):.4f}\n")
    
    total_points = nx * ny * nz
    f.write(f"POINT_DATA {total_points}\n")
    
    # Contraction state (0 = relaxed, 1 = peak contraction)
    contraction_wave_pos = 50  # µm - position of contraction wave
    
    # Calcium concentration
    f.write("SCALARS calcium_concentration float\n")
    f.write("LOOKUP_TABLE default\n")
    
    for k in range(nz):
        z = k * fiber_length / (nz - 1)
        
        # Calcium wave propagates along fiber
        dist_from_wave = abs(z - contraction_wave_pos)
        ca_wave = math.exp(-(dist_from_wave**2) / 200)
        
        for j in range(ny):
            y = -30 + j * 4
            for i in range(nx):
                x = -30 + i * 4
                r = math.sqrt(x**2 + y**2)
                
                if r < fiber_radius:
                    # Calcium released from SR, higher at myofibril core
                    radial_factor = 1 - 0.3 * (r / fiber_radius)
                    ca = 10 * ca_wave * radial_factor  # µM
                    ca = max(0.1, ca)  # Basal level
                else:
                    ca = 0
                
                f.write(f"{ca:.3f}\n")
    
    # Sarcomere position (banding pattern)
    f.write("SCALARS sarcomere_band float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * fiber_length / (nz - 1)
        
        # Position within sarcomere
        sarcomere_pos = (z % sarcomere_length) / sarcomere_length
        
        # A-band (myosin), I-band (actin only), Z-line
        if sarcomere_pos < 0.05 or sarcomere_pos > 0.95:
            band = 2.0  # Z-line (dense)
        elif 0.25 < sarcomere_pos < 0.75:
            band = 1.0  # A-band
        else:
            band = 0.5  # I-band
        
        for j in range(ny):
            for i in range(nx):
                x = -30 + i * 4
                y = -30 + j * 4
                r = math.sqrt(x**2 + y**2)
                
                if r < fiber_radius:
                    f.write(f"{band:.2f}\n")
                else:
                    f.write("0\n")
    
    # Force generation
    f.write("SCALARS force_generation float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * fiber_length / (nz - 1)
        dist_from_wave = abs(z - contraction_wave_pos)
        
        # Force follows calcium with slight delay
        force_wave = math.exp(-((dist_from_wave - 5)**2) / 150)
        
        for j in range(ny):
            for i in range(nx):
                x = -30 + i * 4
                y = -30 + j * 4
                r = math.sqrt(x**2 + y**2)
                
                if r < fiber_radius:
                    force = 100 * force_wave * (1 - 0.2 * (r / fiber_radius))  # pN per myosin
                else:
                    force = 0
                
                f.write(f"{force:.2f}\n")
    
    # ATP consumption rate
    f.write("SCALARS atp_consumption float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * fiber_length / (nz - 1)
        dist_from_wave = abs(z - contraction_wave_pos)
        
        # ATP used during cross-bridge cycling
        activity = math.exp(-(dist_from_wave**2) / 180)
        
        for j in range(ny):
            for i in range(nx):
                x = -30 + i * 4
                y = -30 + j * 4
                r = math.sqrt(x**2 + y**2)
                
                if r < fiber_radius:
                    atp = 50 * activity  # µM/s
                else:
                    atp = 0
                
                f.write(f"{atp:.2f}\n")
    
    # Displacement vector (shortening)
    f.write("VECTORS displacement float\n")
    for k in range(nz):
        z = k * fiber_length / (nz - 1)
        dist_from_wave = abs(z - contraction_wave_pos)
        
        contraction = math.exp(-(dist_from_wave**2) / 200)
        
        for j in range(ny):
            for i in range(nx):
                x = -30 + i * 4
                y = -30 + j * 4
                r = math.sqrt(x**2 + y**2)
                
                if r < fiber_radius:
                    # Axial shortening
                    dz = -0.2 * contraction * (z - fiber_length/2) / (fiber_length/2)
                    # Slight radial thickening (constant volume)
                    dr = 0.05 * contraction
                    if r > 0:
                        dx = dr * x / r
                        dy = dr * y / r
                    else:
                        dx, dy = 0, 0
                else:
                    dx, dy, dz = 0, 0, 0
                
                f.write(f"{dx:.4f} {dy:.4f} {dz:.4f}\n")

print(f"Generated {filename} with {total_points} points")
print("Model: Skeletal muscle fiber with sarcomere dynamics")
print("Features: Calcium, Sarcomere bands, Force, ATP consumption")
