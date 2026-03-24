import numpy as np
import os
import pandas as pd
import shutil
import sys

result_dir = "../simulation_output"
metadata_file = result_dir + "/init_conditions_simulations.csv"
evolution_dir = result_dir + "/evolution_of_averages"
results_dir_distribution = result_dir + "/distributions_size_dynamics"

def delete_simulations(sim_id_list):

    """sim_id_list: list of simulation ids (int) that should be deleted"""
    
    # --- Confirmation Block ---
    print(f"WARNING: You are about to permanently delete data for IDs: {sim_id_list}")
    confirmation = input("Are you sure you want to proceed? (y/n): ").strip().lower()
    
    if confirmation != 'y':
        print("Operation cancelled. No files were deleted.")
        return
    # --------------------------
    sim_id_list = [int(i) for i in sim_id_list]

    # Update metadata CSV
    if os.path.exists(metadata_file):
        df = pd.read_csv(metadata_file)
        df['sim_id'] = pd.to_numeric(df['sim_id'], errors='coerce')
        df = df[~df['sim_id'].isin(sim_id_list)]
        df.to_csv(metadata_file, index=False)
        print("Metadata file updated.")

    for sim_id in sim_id_list:
        # Delete evolution files
        evolution_file = os.path.join(evolution_dir, f"evolution_metadata_sim_id_{sim_id}.csv")
        if os.path.exists(evolution_file):
            os.remove(evolution_file)

        # Delete distribution folder
        dist_folder_path = os.path.join(results_dir_distribution, f"simid_{sim_id}")
        if os.path.isdir(dist_folder_path):
            shutil.rmtree(dist_folder_path) # Deletes folder and all its contents

    print("\nCleanup complete.")
    return

if __name__ == "__main__":
    # sys.argv[0] is the script name, sys.argv[1:] are the IDs you type
    arguments = sys.argv[1:]
    
    if not arguments:
        print("Usage: python delete_simulations.py ID1 ID2 ID3 ...")
    else:
        try:
            # Convert all terminal arguments to integers
            ids = [int(arg) for arg in arguments]
            delete_simulations(ids)
        except ValueError:
            print("Error: All IDs must be integers.")

