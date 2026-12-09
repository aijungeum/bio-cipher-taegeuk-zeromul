# /// script
# requires-python = ">=3.11"
# dependencies = [
#     "rdkit>=2026.9.3",
# ]
# ///

# z2_closed_loop_3d.py
# 역설계된 신규 SMILES의 실제 3D 원자 좌표(Conformer) 생성 및 1M17 포켓 정렬 스크립트
import csv
import sys
from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

def generate_3d_conformers_from_csv(
    csv_path: str = "testdata/custom_egfr.csv",
    out_sdf: str = "testdata/custom_egfr_true3d.sdf",
    pocket_center: tuple[float, float, float] = (23.0, 0.5, 53.5),
) -> None:
    writer = Chem.SDWriter(out_sdf)
    with open(csv_path, "r", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            smi = row["SMILES"]
            mol = Chem.MolFromSmiles(smi)
            if mol is None:
                continue

            # 1. 수소 추가 후 ETKDGv3 기반 실제 3D 배좌 생성 및 MMFF94 에너지 최소화
            mol_h = Chem.AddHs(mol)
            params = AllChem.ETKDGv3()
            params.randomSeed = 20261209
            AllChem.EmbedMolecule(mol_h, params)
            AllChem.MMFFOptimizeMolecule(mol_h, maxIters=500)
            mol_3d = Chem.RemoveHs(mol_h)

            # 2. 생성된 3D 좌표의 무게중심을 표적 포켓(1M17 활성 부위) 중심으로 평행 이동
            conf = mol_3d.GetConformer()
            n_atoms = mol_3d.GetNumAtoms()
            cx = sum(conf.GetAtomPosition(i).x for i in range(n_atoms)) / n_atoms
            cy = sum(conf.GetAtomPosition(i).y for i in range(n_atoms)) / n_atoms
            cz = sum(conf.GetAtomPosition(i).z for i in range(n_atoms)) / n_atoms

            dx, dy, dz = pocket_center[0] - cx, pocket_center[1] - cy, pocket_center[2] - cz
            for i in range(n_atoms):
                pos = conf.GetAtomPosition(i)
                conf.SetAtomPosition(i, (pos.x + dx, pos.y + dy, pos.z + dz))

            # 3. 약물유사성(Lipinski 물성) 및 기존 Zero-MUL/IP 메타데이터 병합
            mol_3d.SetProp("_Name", row["Candidate_ID"])
            mol_3d.SetProp("SMILES", smi)
            mol_3d.SetProp("Total_Fitness", row["Total_Fitness"])
            mol_3d.SetProp("MolWt", f"{Descriptors.MolWt(mol_3d):.2f}")
            mol_3d.SetProp("LogP", f"{Descriptors.MolLogP(mol_3d):.2f}")
            mol_3d.SetProp("AJE_PUA_17_Signature", row["AJE_PUA_17_Signature"])
            writer.write(mol_3d)

            print(
                f"[{row['Candidate_ID']}] 3D 배좌 생성 완료 | 원자수: {n_atoms} | "
                f"MW: {Descriptors.MolWt(mol_3d):.1f} | LogP: {Descriptors.MolLogP(mol_3d):.2f}"
            )
    writer.close()
    print(f"\n[완료] 실제 3D 좌표가 반영된 SDF 저장됨: {out_sdf}")

if __name__ == "__main__":
    csv_in = sys.argv[1] if len(sys.argv) > 1 else "testdata/custom_egfr.csv"
    sdf_out = sys.argv[2] if len(sys.argv) > 2 else "testdata/custom_egfr_true3d.sdf"
    generate_3d_conformers_from_csv(csv_in, sdf_out)
