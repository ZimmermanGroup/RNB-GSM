from collections import Counter
import os
import sys
import subprocess
from os import listdir

### Given a list of smiles, prepare calculation scripts and submit the jobs
### Also save a file that lists the atom indices of C and X

def open_file_starting_with(prefix, directory="./"):
    # Find the first file that starts with 'prefix' and ends with '.txt'
    
    
    file_to_open = next((f for f in os.listdir(directory) if f.startswith(prefix) and f.endswith('.out')), None)
    
    if file_to_open:
        file_path = os.path.join(directory, file_to_open)
        with open(file_path, 'r') as file:
            return (file.read())
    return None


# def extract_file_name_ending_with(num, directory= "./../"):
#     # List all files in the directory
#     all_files = os.listdir(directory)
    
#     # Filter files that start with the specified prefix
#     matching_files = [f for f in all_files if f.startswith(num) and f.endswith(".out")]
    
#     if matching_files:
#         file_name = matching_files[0]
#         # Remove the suffix from the file name
#         base_name = file_name[:-len(".out")]
#         return base_name
#     else:
#         return None




def extract_lines(prefix, directory="./../2geomOpt"):
    start_word = "Step"
    end_word = "END OF MOLDEN-FORMATTED INPUT FILE"

    # Get file content
    content = open_file_starting_with(prefix, directory)
    if content is None:
        print("No file found.")
        return None, 0

    # List to hold the lines between start and end
    extracted_lines = []
    found_end = False

    # Split the content into lines
    lines = content.splitlines()

    # Iterate through the lines in reverse
    for line in reversed(lines):
        if end_word in line:
            found_end = True
        elif start_word in line and found_end:
            break
        elif found_end:
            extracted_lines.append(line)

    # Since we collected lines in reverse, we need to reverse the list
    extracted_lines.reverse()

    # Output the result
    result = "\n".join(extracted_lines)
    count = len(extracted_lines)-1  # Count the number of extracted lines
    return result, count
    
##for multiplicity
# def extract_line_after_word(prefix, target_word = "$molecule"):
#     content = open_file_starting_with(prefix, directory="./../")
#     if content is None:
#         print("No file found.")
#         return None

#     # Split the content into lines
#     lines = content.splitlines()

#     for i, line in enumerate(lines):
#         if target_word in line:
#             # Check if the next line exists
#             if i + 1 < len(lines):
#                 return lines[i + 1]
#     return None


def write_inp_file(num, output_filename):

    directory = "./scratch"  # Specify the directory separately
    output_file_path = os.path.join(directory, output_filename)

    if not os.path.exists(directory):
        os.makedirs(directory)
    
    with open(output_file_path, "w") as fh :
        ### Geometry Optimization
        result, count = extract_lines(num)
        fh.writelines(f"{count}\n")
        fh.writelines("\n")

        fh.write(result)
        
        fh.writelines("\n")
    
    fh.close()    


# def write_ISO_file(output_filename):

#     directory = "./"  # Specify the directory separately
#     output_file_path = os.path.join(directory, output_filename)

#     if not os.path.exists(directory):
#         os.makedirs(directory)
    
#     with open(output_file_path, "w") as fh :
#         ### Geometry Optimization
        
#         fh.writelines("NEW\n")
#         fh.writelines("\n")
    
#     fh.close()    



def make_slurm_sbatch(stringnum):
    directory = "./scratch"  # Specify the directory separately
    output_filename = "slurm_gogsm.sbatch"
    output_file_path = os.path.join(directory, output_filename)

    with open(output_file_path, 'w') as fh:
        fh.writelines("#!/bin/bash\n")
        fh.writelines(f"#SBATCH --array={stringnum}\n")
        fh.writelines(f"#SBATCH -N 1 --ntasks-per-node=14 --time=5-00:00:00\n")
        fh.writelines(f"#SBATCH -e ssm.qsh.err -o ssm.qsh.out\n")
        fh.writelines("#SBATCH -A zimmerman\n")
        fh.writelines("#SBATCH -p zimintel --job-name=SEs\n")
        #fh.writelines("#SBATCH --mail-type=END --mail-user=fujisato@umich.edu\n")
        fh.writelines("\n")
        fh.writelines("item=$SLURM_ARRAY_TASK_ID\n")
        fh.writelines('ID=`printf "%0*d\\n" 4 ${item}`\n')
        fh.writelines("\n")
        fh.writelines('hostname\n')
        fh.writelines("module load qchem/feb2019/env_intel_2018_parallel\n")
        fh.writelines("module load intel/oneapi/mkl/2021.1.1\n")
        fh.writelines("\n")
        fh.writelines("export OMP_NUM_THREADS=2\n")
        fh.writelines("\n")
        
        fh.writelines("./gsm $item 14 > scratch/paragsm$ID\n")
        fh.writelines("\n")
        fh.writelines("rm $QCSCRATCH\n")
        fh.writelines("\n")
        

def submit_jobs():
    subprocess.run(['sbatch', "scratch/slurm_gogsm.sbatch"])


def make_xyz_inp_and_submit(stringnum, num):
    
    #nameinmiddle = extract_file_name_ending_with(num, directory= "./")

    #prefix = num
    output_filename = f"initial00{stringnum}.xyz"
    
    write_inp_file(num, output_filename)

    # output_filenameISO = f"ISOMER00{stringnum}"
    # write_ISO_file(output_filenameISO)

    ### make slurm script
    make_slurm_sbatch(stringnum)

    # Path to the SLURM script
    sbatch_file_path = "./SLURM.sbatch"
    
    ### submit the job
    submit_jobs()
        
            
def main(stringnum, num):
    make_xyz_inp_and_submit(stringnum, num)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python script.py <stringnum> <num> <num2>")
    # assumes that there's only one keyword after the filename when running the script.
    else:
        stringnum = sys.argv[1]
        num = sys.argv[2]
        main(stringnum, num,)