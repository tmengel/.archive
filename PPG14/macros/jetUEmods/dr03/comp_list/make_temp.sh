# unique to each
comm -12 grl_fin.list old.list > common_runs.list
echo "Number of common runs between fin and oud: $(wc -l common_runs.list)"

# runs to remove (saved to outstanding.list)
comm -23 grl_fin.list old.list > not_in_old.list
comm -23 old.list grl_fin.list > not_in_fin.list
echo "Number of runs in fin but not in old: $(wc -l not_in_old.list)"
echo "Number of runs in old but not in fin: $(wc -l not_in_fin.list)"

