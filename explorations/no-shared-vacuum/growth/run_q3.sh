P=$1
for c in "4 link random 1000 12 1" "4 link random 2000 6 2" "4 link random 4000 4 3" "4 link random 8000 2 4" "4 link lattice 1000 6 1" "4 link lattice 2000 3 2" "4 link lattice 4000 2 3" "4 link lattice 8000 1 4" \
 "2 rel random 1000 12 1" "2 rel random 2000 6 2" "2 rel random 4000 4 3" "2 rel random 8000 2 4" "2 mass0.5 random 1000 12 1" "2 mass0.5 random 2000 6 2" "2 mass0.5 random 4000 4 3" "2 mass0.5 random 8000 2 4" \
 "2 link random 1000 12 1" "2 link random 2000 6 2" "2 link random 4000 4 3" "2 link random 8000 2 4"; do $P smooth.py $c; done > smooth.txt
for c in "4 link random 500 8 1" "4 link random 1000 6 1" "4 link random 2000 3 2" "4 link random 4000 2 3" "4 link random 7000 1 4" "2 mass0.5 random 1000 6 1" "2 mass0.5 random 2000 3 2" "2 mass0.5 random 4000 2 3" "2 mass0.5 random 7000 1 4"; do $P quiet.py $c; done > quiet.txt
