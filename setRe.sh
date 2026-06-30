#!/bin/sh
# Set the Reynolds number by editing nu in constant/transportProperties.
# Usage:  ./setRe.sh 200
[ -z "$1" ] && { echo "usage: ./setRe.sh <Re>"; exit 1; }
NU=$(python3 -c "print(1.0/$1)")   # nu = U*D/Re = 1*1/Re
sed -i "s/^nu .*/nu              [0 2 -1 0 0 0 0] $NU;/" constant/transportProperties
echo "Re=$1  ->  nu=$NU  (written to constant/transportProperties)"
