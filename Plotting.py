from Bio.PDB import PDBParser
import numpy as np
import matplotlib.pyplot as plt

def analyze_pdb(file_path, point1=(10,'A'), point2=(50,'A')):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("TCR", file_path)

    chains = list(structure.get_chains())
    num_chains = len(chains)
    chain_ids = [c.id for c in chains]  # هنا بنجمع أسماء السلاسل

    residues = list(structure.get_residues())
    num_residues = len(residues)

    res1 = structure[0][point1[1]][point1[0]]
    res2 = structure[0][point2[1]][point2[0]]

    atom1 = res1['CA']
    atom2 = res2['CA']
    distance = np.linalg.norm(atom1.coord - atom2.coord)

    return num_residues, num_chains, distance, chain_ids

# ملفات PDB
resting_file = "1TCR.pdb"
active_file = "9GV6.pdb"

resting_data = analyze_pdb(resting_file)
active_data = analyze_pdb(active_file)

print("Resting TCR:", resting_data[:3])  # أول 3 قيم (residues, chains, distance)
print("Active TCR:", active_data[:3])

print("Resting chains:", resting_data[3])
print("Active chains:", active_data[3])

# مقارنة المسافة
labels = ["Resting", "Active"]
distances = [resting_data[2], active_data[2]]

plt.bar(labels, distances, color=['blue','red'])
plt.ylabel("Distance (Å)")
plt.title("TCR Conformational Change")
plt.show()





from Bio.PDB import PDBParser, Superimposer
import numpy as np
import matplotlib.pyplot as plt

def chain_info(file_path):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("TCR", file_path)

    chain_residues = {}
    for chain in structure[0]:
        residues = [res for res in chain if res.id[0] == ' ']  # نتأكد إنها residues حقيقية
        chain_residues[chain.id] = residues
    return chain_residues

def center_of_mass(residues):
    coords = []
    for res in residues:
        if "CA" in res:  # نستخدم ذرة Alpha Carbon
            coords.append(res["CA"].coord)
    return np.mean(coords, axis=0) if coords else np.array([0,0,0])

def compute_rmsd(chain1_residues, chain2_residues):
    # ناخد الذرات المشتركة (CA فقط)
    atoms1 = [res["CA"] for res in chain1_residues if "CA" in res]
    atoms2 = [res["CA"] for res in chain2_residues if "CA" in res]

    # نخليهم بنفس الطول (الأقصر)
    min_len = min(len(atoms1), len(atoms2))
    atoms1 = atoms1[:min_len]
    atoms2 = atoms2[:min_len]

    sup = Superimposer()
    sup.set_atoms(atoms1, atoms2)
    sup.apply(atoms2)
    return sup.rms

# ملفات PDB
resting_file = "1TCR.pdb"
active_file = "9GV6.pdb"

# تحليل الملفات
resting_chains = chain_info(resting_file)
active_chains = chain_info(active_file)

# عدد الـ residues في α و β
resting_alpha = len(resting_chains.get("A", []))
resting_beta  = len(resting_chains.get("B", []))
active_alpha  = len(active_chains.get("A", []))
active_beta   = len(active_chains.get("B", []))

print("Resting α residues:", resting_alpha)
print("Resting β residues:", resting_beta)
print("Active α residues:", active_alpha)
print("Active β residues:", active_beta)

# حساب مركز الكتلة لكل Chain
resting_A_center = center_of_mass(resting_chains.get("A", []))
resting_B_center = center_of_mass(resting_chains.get("B", []))
active_A_center  = center_of_mass(active_chains.get("A", []))
active_B_center  = center_of_mass(active_chains.get("B", []))

# المسافة بين α و β
resting_distance = np.linalg.norm(resting_A_center - resting_B_center)
active_distance  = np.linalg.norm(active_A_center - active_B_center)

print("Resting α-β distance:", resting_distance)
print("Active α-β distance:", active_distance)

# حساب RMSD بين Resting و Active (α و β)
rmsd_alpha = compute_rmsd(resting_chains.get("A", []), active_chains.get("A", []))
rmsd_beta  = compute_rmsd(resting_chains.get("B", []), active_chains.get("B", []))

print("RMSD α (Resting vs Active):", rmsd_alpha)
print("RMSD β (Resting vs Active):", rmsd_beta)

# رسم مقارنة المسافة
labels = ["Resting α-β", "Active α-β"]
distances = [resting_distance, active_distance]

plt.bar(labels, distances, color=['blue','red'])
plt.ylabel("Distance (Å)")
plt.title("TCR α-β Center Distance")
plt.show()
