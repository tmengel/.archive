# unique to each
comm -23 grl_v1.list <(sort -u grl_v2.list grl_v3.list) > unique_v1.list
comm -23 grl_v2.list <(sort -u grl_v1.list grl_v3.list) > unique_v2.list
comm -23 grl_v3.list <(sort -u grl_v1.list grl_v2.list) > unique_v3.list

echo "v1 number of runs: $(wc -l grl_v1.list) , unique: $(wc -l unique_v1.list)"
echo "v2 number of runs: $(wc -l grl_v2.list) , unique: $(wc -l unique_v2.list)"
echo "v3 number of runs: $(wc -l grl_v3.list) , unique: $(wc -l unique_v3.list)"

# pairwise overlaps
comm -12 grl_v1.list grl_v2.list > shared_v1v2.list
comm -12 grl_v1.list grl_v3.list > shared_v1v3.list
comm -12 grl_v2.list grl_v3.list > shared_v2v3.list

echo "v1-v2 shared: $(wc -l shared_v1v2.list)"
echo "v1-v3 shared: $(wc -l shared_v1v3.list)"
echo "v2-v3 shared: $(wc -l shared_v2v3.list)"


# shared by all three
comm -12 grl_v1.list grl_v2.list | comm -12 - grl_v3.list > shared_v1v2v3.list

echo "shared by all three: $(wc -l shared_v1v2v3.list)"
