"""
Neural Signal Propagation - Biomedical ParaView Visualization
Models action potential propagation along a myelinated axon.
Simulates nodes of Ranvier and saltatory conduction.
Author: Stacey Blakeney
"""
import math

filename = "neural_signal.vtk"

# Axon parameters
axon_length = 5.0      # mm
axon_radius = 0.005    # mm (5 µm)
num_nodes = 8          # Nodes of Ranvier
internode_length = axon_length / num_nodes

nx, ny, nz = 10, 10, 100

with open(filename, "w") as f:
    f.write("# vtk DataFile Version 2.0\n")
    f.write("Neural Signal - Action Potential Propagation\n")
    f.write("ASCII\n")
    f.write("DATASET STRUCTURED_POINTS\n")
    f.write(f"DIMENSIONS {nx} {ny} {nz}\n")
    f.write(f"ORIGIN -0.05 -0.05 0\n")
    f.write(f"SPACING 0.01 0.01 {axon_length/(nz-1):.6f}\n")
    
    total_points = nx * ny * nz
    f.write(f"POINT_DATA {total_points}\n")
    
    # Membrane potential (mV)
    f.write("SCALARS membrane_potential float\n")
    f.write("LOOKUP_TABLE default\n")
    
    potentials = []
    for k in range(nz):
        z = k * axon_length / (nz - 1)
        
        # Determine if at node of Ranvier
        node_positions = [i * internode_length for i in range(num_nodes + 1)]
        min_node_dist = min(abs(z - np) for np in node_positions)
        at_node = min_node_dist < 0.1
        
        # Action potential wave (traveling along axon)
        wave_position = 2.5  # mm - current position of AP peak
        wave_width = 0.3     # mm
        
        for j in range(ny):
            y = -0.05 + j * 0.01
            for i in range(nx):
                x = -0.05 + i * 0.01
                
                r = math.sqrt(x**2 + y**2)
                
                if r < axon_radius * 10:  # Inside axon region
                    # Resting potential
                    V_rest = -70  # mV
                    
                    # Action potential shape (Hodgkin-Huxley like)
                    dist_from_wave = z - wave_position
                    
                    if -0.5 < dist_from_wave < 0.5:
                        # Depolarization and repolarization
                        if dist_from_wave < 0:
                            # Rising phase
                            V = V_rest + 100 * math.exp(-((dist_from_wave + 0.2)**2) / 0.02)
                        else:
                            # Falling phase + hyperpolarization
                            V = V_rest + 100 * math.exp(-(dist_from_wave**2) / 0.03) - 10 * math.exp(-((dist_from_wave - 0.3)**2) / 0.02)
                    else:
                        V = V_rest
                    
                    # Enhanced signal at nodes
                    if at_node:
                        V += 5 * math.sin(z * 10)
                else:
                    V = 0  # Outside axon
                
                potentials.append(V)
                f.write(f"{V:.2f}\n")
    
    # Sodium channel density (higher at nodes)
    f.write("SCALARS sodium_channel_density float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * axon_length / (nz - 1)
        node_positions = [i * internode_length for i in range(num_nodes + 1)]
        min_node_dist = min(abs(z - np) for np in node_positions)
        
        for j in range(ny):
            for i in range(nx):
                x = -0.05 + i * 0.01
                y = -0.05 + j * 0.01
                r = math.sqrt(x**2 + y**2)
                
                if r < axon_radius * 10:
                    # High density at nodes, low in internodes
                    density = 1000 * math.exp(-(min_node_dist**2) / 0.01) + 50
                else:
                    density = 0
                f.write(f"{density:.1f}\n")
    
    # Myelin thickness
    f.write("SCALARS myelin_thickness float\n")
    f.write("LOOKUP_TABLE default\n")
    for k in range(nz):
        z = k * axon_length / (nz - 1)
        node_positions = [i * internode_length for i in range(num_nodes + 1)]
        min_node_dist = min(abs(z - np) for np in node_positions)
        
        for j in range(ny):
            for i in range(nx):
                x = -0.05 + i * 0.01
                y = -0.05 + j * 0.01
                r = math.sqrt(x**2 + y**2)
                
                if r < axon_radius * 10:
                    # Thick myelin between nodes, none at nodes
                    if min_node_dist > 0.1:
                        thickness = 0.002 * (1 - math.exp(-(min_node_dist**2) / 0.05))
                    else:
                        thickness = 0
                else:
                    thickness = 0
                f.write(f"{thickness:.6f}\n")
    
    # Ion current direction
    f.write("VECTORS ion_current float\n")
    for k in range(nz):
        z = k * axon_length / (nz - 1)
        wave_position = 2.5
        
        for j in range(ny):
            y = -0.05 + j * 0.01
            for i in range(nx):
                x = -0.05 + i * 0.01
                r = math.sqrt(x**2 + y**2)
                
                if r < axon_radius * 10 and r > 0:
                    dist_from_wave = z - wave_position
                    
                    # Inward current during depolarization
                    if -0.3 < dist_from_wave < 0.1:
                        magnitude = 0.5 * math.exp(-(dist_from_wave**2) / 0.02)
                        ix = -x / r * magnitude
                        iy = -y / r * magnitude
                        iz = 0.1
                    # Outward current during repolarization
                    elif 0.1 < dist_from_wave < 0.4:
                        magnitude = 0.3 * math.exp(-((dist_from_wave - 0.2)**2) / 0.02)
                        ix = x / r * magnitude
                        iy = y / r * magnitude
                        iz = 0.05
                    else:
                        ix, iy, iz = 0, 0, 0
                else:
                    ix, iy, iz = 0, 0, 0
                
                f.write(f"{ix:.4f} {iy:.4f} {iz:.4f}\n")

print(f"Generated {filename} with {total_points} points")
print("Model: Myelinated axon with action potential")
print("Features: Membrane potential, Na+ channels, Myelin, Ion currents")
