#!/usr/bin/env python3
# Rev. 2025/09/17 Modified by Hao Kang
# Extract molecular descriptors from Multiwfn

# Changelog:
# 2025/09/17 - hkang
#   - Further modified by hkang to handle open-shell α/β orbitals
# 2025/09/15 - Hao Kang
#   - Initial version.
#   - Implemented basic descriptor extraction from Multiwfn output.

import datetime
import os
import re
import subprocess
import time
import pandas as pd

def call_Multiwfn(all_target_files):
    result_file_list = []
    total_num_files = len(all_target_files)
    assert total_num_files > 0, "No target file was found!"
    print(f'Total {total_num_files} \'*{os.path.splitext(all_target_files[0])[1]}\' files were found.')
    print('Using Multiwfn to calculate various descriptors...')

    input_stream_command = [0, 100, 21, 'size', 0, 'MPP', 'a', 'n', 'q', 0, 
                            300, 5, 0, 8, 8, 1, 'h-1', 'h', 'l', 'l+1', 0, -10, 
                            12, 0, -1, 2, 2, 0, -1, 2, 4, 0, -1, -1, 'q']
    input_stream = "\n".join(list(map(str, input_stream_command)))
    for i, target_file in enumerate(all_target_files, start=1):
        view_bar(i, total_num_files)
        result_file = os.path.splitext(target_file)[0] + ".txt"
        arg = f'Multiwfn {target_file} << EOF > {result_file}\n{input_stream}\nEOF\n'
        subprocess.run(arg, shell=True)
        result_file_list.append(result_file)
    print('\n')
    
    return result_file_list

def search(ini_path, target_file_name):
    target_list = []
    for root, dirs, files in os.walk(ini_path, topdown=True):
        for f in files:     
            if re.search(target_file_name, f):
                full_path = os.path.join(root, f)
                target_list.append(full_path)
    return target_list

def data_extraction(file_list):
    data = []
    for file in file_list:
        with open(file, 'r') as f:
            content = f.read()
            lines = content.splitlines()
        
        sample_name = os.path.basename(file)
        sample_name = os.path.splitext(sample_name)[0]
        
        # ODI
        pattern = r'Orbital delocalization index:\s*([\d.]+)'
        odi_values = [float(value) for value in re.findall(pattern, content)]
        odi_homo_1, odi_homo, odi_lumo, odi_lumoadd1 = odi_values[:4]
        odi_mean = sum(odi_values) / len(odi_values)
        odi_std = (sum((x - odi_mean) ** 2 for x in odi_values) / len(odi_values)) ** 0.5

        # 初始化变量
        homo = lumo = homo_lumo_gap = None
        homo_number = None
        alpha_homo = beta_homo = alpha_lumo = beta_lumo = None
        alpha_gap = beta_gap = None

        for line in lines:
            # 基本分子信息
            if ' Atoms:  ' in line:
                atom_num = int(line.split(': ')[1].split(',')[0])
            elif ' Molecule weight:      ' in line:
                weight = float(line.split(': ')[1].split(' Da')[0])

            # 闭壳层 HOMO/LUMO
            elif 'Orbital' in line and 'HOMO' in line and 'alpha' not in line and 'beta' not in line:
                homo = float(re.search(r'energy:\s+([\d.-]+)', line).group(1))
                homo_number = int(re.search(r'Orbital\s+(\d+)', line).group(1))
            elif 'Orbital' in line and 'LUMO' in line and 'alpha' not in line and 'beta' not in line:
                lumo = float(re.search(r'energy:\s+([\d.-]+)', line).group(1))
            elif 'HOMO-LUMO gap:' in line and 'alpha' not in line and 'beta' not in line:
                homo_lumo_gap = float(re.search(r'gap:\s+([\d.-]+)', line).group(1))

            # 开壳层 α/β
            elif 'alpha-HOMO' in line:
                alpha_homo = float(re.search(r'energy:\s+([\d.-]+)', line).group(1))
            elif 'beta-HOMO' in line:
                beta_homo = float(re.search(r'energy:\s+([\d.-]+)', line).group(1))
            elif 'alpha-LUMO' in line:
                alpha_lumo = float(re.search(r'energy:\s+([\d.-]+)', line).group(1))
            elif 'beta-LUMO' in line:
                beta_lumo = float(re.search(r'energy:\s+([\d.-]+)', line).group(1))
            elif 'HOMO-LUMO gap of alpha orbitals:' in line:
                alpha_gap = float(line.split()[5])
            elif 'HOMO-LUMO gap of beta orbitals:' in line:
                beta_gap = float(line.split()[5])

            # 形状相关
            elif 'Farthest distance:' in line:
                farthest_distance = float(re.search(r'---\s+([\d.]+)', line).group(1))
            elif ' Radius of the system:' in line:
                mol_radius = float(re.search(r'system:\s+([\d.]+)', line).group(1))
            elif ' Length of the three sides:' in line:
                mol_size = list(map(float, re.findall(r'([\d.]+)', line)))
                sorted_mol_size = sorted(mol_size)
                mol_size_short, mol_size_2, mol_size_l = sorted_mol_size
                length_ratio = mol_size_l / sum(mol_size)
                len_div_diameter = mol_size_l / (2 * mol_radius)

            # 形状与矩
            elif 'Molecular planarity parameter (MPP) is' in line:
                mpp = float(re.search(r'is\s+([\d.]+)', line).group(1))
            elif ' Span of deviation from plane (SDP) is' in line:
                sdp = float(re.search(r'is\s+([\d.]+)', line).group(1))   
            elif "Magnitude of dipole moment:" in line:
                dipole_moment = float(re.search(r'a.u.\s+([\d.]+)', line).group(1))
            elif "Magnitude: |Q_2|=" in line:
                quadrupole_moment = float(re.search(r'\|Q_2\|=\s+([\d.]+)', line).group(1))
            elif "Magnitude: |Q_3|=" in line:
                octopole_moment = float(re.search(r'\|Q_3\|=\s+([\d.]+)', line).group(1))

        # 表面性质部分（保持原逻辑）
        partindex=0 
        for idx, line in enumerate(lines):
            if '       ================= Summary of surface analysis =================' in line:
                partindex+=1
                if partindex == 1:
                    start_idx = idx + 2
                    line = lines[start_idx]
                    volume = float(line.split('Volume: ')[1].split('Bohr^3')[0])
                    line = lines[start_idx+1]
                    density = float(line.split('(M/V):')[1].split('g/cm^3')[0])
                    line = lines[start_idx+2]
                    espmin = float(line.split(' Minimal value:  ')[1].split('kcal/mol')[0])
                    espmax = float(line.split('Maximal value: ')[1].split('kcal/mol')[0])
                    line = lines[start_idx+3]
                    overall_surf_area = float(line.split('Overall surface area:')[1].split('Bohr^2')[0])
                    line = lines[start_idx+4]
                    pos_surf_area = float(line.split('area:')[1].split('Bohr^2')[0])
                    line = lines[start_idx+5]
                    neg_surf_area = float(line.split('area:')[1].split('Bohr^2')[0])
                    line = lines[start_idx+6]
                    overall_ave = float(line.split('value:')[1].split('a.u.')[0])
                    line = lines[start_idx+7]
                    pos_ave = float(line.split('value:')[1].split('a.u.')[0])
                    line = lines[start_idx+8]
                    neg_ave = float(line.split('value:')[1].split('a.u.')[0])
                    line = lines[start_idx+9]
                    Over_var = float(line.split(':')[1].split('a.u.')[0])
                    line = lines[start_idx+12]
                    nu = float(line.split(':')[1])
                    line = lines[start_idx+14]
                    Pi = float(line.split(':')[1].split('a.u.')[0])
                    line = lines[start_idx+15]
                    MPI = float(line.split(':')[1].split('eV')[0])
                    line = lines[start_idx+16]
                    nonpolar_area = float(line.split('Angstrom^2  (')[1].split('%)')[0])
                    line = lines[start_idx+17]
                    polar_area = float(line.split('Angstrom^2  (')[1].split('%)')[0])

                elif partindex == 2:
                    start_idx = idx + 4
                    line = lines[start_idx]
                    aliemin = float(line.split(' Minimal value:  ')[1].split('eV')[0])
                    aliemax = float(line.split('Maximal value: ')[1].split('eV')[0])
                    line = lines[start_idx+4]
                    alie_ave = float(line.split('value:')[1].split('a.u.')[0])
                    line = lines[start_idx+5]
                    alie_var = float(line.split(':')[1].split('a.u.')[0])

                elif partindex == 3:
                    start_idx = idx + 4
                    line = lines[start_idx]
                    leamin = float(line.split(' Minimal value:  ')[1].split('eV')[0])
                    leamax = float(line.split('Maximal value: ')[1].split('eV')[0])
                    line = lines[start_idx+4]
                    lea_ave = float(line.split('value:')[1].split('a.u.')[0])
                    line = lines[start_idx+7]
                    lea_var = float(line.split(':')[1].split('a.u.')[0])

        # 汇总结果
        data.append([
            sample_name, atom_num, weight,
            homo, homo_number, lumo, homo_lumo_gap,
            alpha_homo, beta_homo, alpha_lumo, beta_lumo, alpha_gap, beta_gap,
            odi_homo_1, odi_homo, odi_lumo, odi_lumoadd1, odi_mean, odi_std, 
            farthest_distance, mol_radius, mol_size_short, mol_size_2, mol_size_l, 
            length_ratio, len_div_diameter, mpp, sdp, dipole_moment, quadrupole_moment,
            octopole_moment, volume, density, espmin, espmax, 
            overall_surf_area, pos_surf_area, neg_surf_area, overall_ave, 
            pos_ave, neg_ave, Over_var, nu, Pi, MPI, nonpolar_area,
            polar_area, aliemin, aliemax, alie_ave, alie_var, 
            leamin, leamax, lea_ave, lea_var
        ])
    
    df = pd.DataFrame(data, columns=[
        'SampleName', 'AtomNum', 'Weight',
        'HOMO', 'HOMO_number', 'LUMO', 'HOMO_LUMO_Gap',
        'Alpha_HOMO','Beta_HOMO','Alpha_LUMO','Beta_LUMO','Alpha_Gap','Beta_Gap',
        'ODI_HOMO_1', 'ODI_HOMO', 'ODI_LUMO', 'ODI_LUMO_Add1', 'ODI_Mean', 'ODI_Std', 
        'Farthest_Distance', 'Mol_Radius','Mol_Size_Short', 'Mol_Size_2', 'Mol_Size_L', 
        'Length_Ratio', 'Len_Div_Diameter', 'MPP', 'SDP', 'Dipole_Moment', 'Quadrupole_Moment',
        'Octopole_Moment', 'Volume', 'Density', 'ESPmin', 'ESPmax', 
        'Overall_Surface_Area', 'Pos_Surface_Area', 'Neg_Surface_Area', 'Overall_Average', 
        'Pos_Average', 'Neg_Average', 'Overall_Variance', 'Nu', 'Pi', 'MPI', 'Nonpolar_Area',
        'Polar_Area', 'ALIEmin', 'ALIEmax', 'ALIE_Ave', 'ALIE_Var', 
        'LEAmin', 'LEAmax', 'LEA_Ave', 'LEA_Var'
    ])
    print(df)
    df.to_csv('Multiwfn_descriptors.csv', index=False)

    print('\nInfo: The results were saved in the following path:\n      {0}'.format(os.getcwd() + os.sep + 'Multiwfn_descriptors.csv'))

def view_bar(current, total):
    p = int(100*current/total)
    a = "#"*int(p/2)
    b = "-"*(50-int(p/2))
    print("\r[{:s}{:s}] {:5.2%} ({:6d} / {:6d})".format(a, b, current/total, current, total), end='')

def total_running_time(end_time, start_time):
    tot_seconds = round(end_time - start_time, 2)
    days = tot_seconds // 86400
    hours = (tot_seconds % 86400) // 3600
    minutes = (tot_seconds % 86400 % 3600)// 60
    seconds = tot_seconds % 60
    print(">> Elapsed time: {0:2d} day(s) {1:2d} hour(s) {2:2d} minute(s) {3:5.2f} second(s) <<".format(int(days),int(hours),int(minutes),seconds))

def descriptor_info():
    print('\n=================================   Descriptor Information   =================================')
    print('> Size:')
    print('    + AtomNum: Number of Atoms                     + Weight: Molecular Weight')
    print('\n> Frontier Orbitals:')
    print('    + HOMO: Highest Occupied Molecular Orbital     + HOMO_number: HOMO Number')
    print('    + LUMO: Lowest Unoccupied Molecular Orbital    + HOMO_LUMO_Gap: HOMO-LUMO Gap')
    print('    + Alpha_HOMO / Beta_HOMO / Alpha_LUMO / Beta_LUMO / Alpha_Gap / Beta_Gap: For open-shell systems')
    print('\n> Orbital Delocalization Index (ODI):')
    print('    + ODI_HOMO_1, ODI_HOMO, ODI_LUMO, ODI_LUMO_Add1, ODI_Mean, ODI_Std')
    print('\n> Shape:')
    print('    + Farthest_Distance, Mol_Radius, Mol_Size_Short, Mol_Size_2, Mol_Size_L')
    print('    + Length_Ratio, Len_Div_Diameter, MPP, SDP')
    print('\n> Moment:')
    print('    + Dipole_Moment, Quadrupole_Moment, Octopole_Moment')
    print('\n> Surface Properties:')
    print('    + Volume, Density, ESPmin, ESPmax, Overall_Surface_Area, Pos_Surface_Area, Neg_Surface_Area')
    print('    + Overall_Average, Pos_Average, Neg_Average, Overall_Variance, Nu, Pi, MPI')
    print('    + Polar_Area, Nonpolar_Area, ALIEmin, ALIEmax, ALIE_Ave, ALIE_Var')
    print('    + LEAmin, LEAmax, LEA_Ave, LEA_Var')
    print('==============================================================================================')

if __name__ == '__main__':
    start_time = time.time()
    start_date = datetime.datetime.now()
    print('      ***  The \'MultiwfnML\' script (Linux) started at {0}  ***\n'.format(start_date.strftime("%Y-%m-%d %H:%M:%S")))

    try:
        current_path = os.getcwd()
        target_file_name = r".*\.fchk$"
        all_target_files = search(current_path, target_file_name)
        result_file_list = call_Multiwfn(all_target_files)
        data_extraction(result_file_list)
        descriptor_info()
    except Exception as e:
        print(f'Error: {e}')
        print('Note that: (1) The "isilent= 1" MUST be set in the settings.ini of Multiwfn.')
        print('           (2) Multiwfn can be DIRECTLY called by using the "Multiwfn" command.')

    end_time = time.time()
    end_date = datetime.datetime.now()
    print('\n      ***  The \'MultiwfnML\' script (Linux) terminated at {0}  ***\n'.format(end_date.strftime("%Y-%m-%d %H:%M:%S")))
    total_running_time(end_time, start_time)

