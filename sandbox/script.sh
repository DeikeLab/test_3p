#!/bin/bash

# List of user IDs
#user_ids=(jc9880 ldeike se2375 sg6157 dh1249 cj3835 mtm5 cm5238 sm9903 zs4456 jshnyder)
user_ids=(mtm5)

# Special user to grant access
special_user="ns8802"

# Subdirectory names
subdirs=(
  wave_ak0.25_bo0020_re2.0e4
  wave_ak0.25_bo1000_re2.0e4
  wave_ak0.35_bo1000_re2.0e4
  wave_ak0.45_bo1000_re2.0e4
  wave_ak0.55_bo0020_re2.0e4
  wave_ak0.55_bo1000_re2.0e4
)

# Source base directory
source_base="/scratch/network/ENV330/ns8802"

# Loop over each user ID
for user_id in "${user_ids[@]}"; do
    # Create the main user directory
    mkdir -p "$user_id"
    chmod og-rwxs "$user_id"
    setfacl -m u:"$user_id":rwx "$user_id"
    setfacl -d -m u:"$user_id":rwx "$user_id"
    setfacl -m u:"$special_user":rwx "$user_id"
    setfacl -d -m u:"$special_user":rwx "$user_id"

    # Create subdirectories and copy files
    for subdir in "${subdirs[@]}"; do
        target_dir="$user_id/$subdir"
        source_dir="$source_base/$subdir"
        
        mkdir -p "$target_dir"
        
        # Copy run.sh and wave from source if they exist
        if [[ -f "$source_dir/run.sh" && -f "$source_dir/wave" ]]; then
            cp "$source_dir/run.sh" "$target_dir/"
            cp "$source_dir/wave" "$target_dir/"
        else
            echo "Warning: Missing run.sh or wave in $source_dir"
        fi
    done

    # Set permissions and ACLs on the top-level user directory
    echo "Finished setup for $user_id"

done
