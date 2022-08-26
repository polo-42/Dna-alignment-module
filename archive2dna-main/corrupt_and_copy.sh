#! /usr/bin/bash

((n_times = $2 - 1))
echo "create initial corrupted file named corrupted.txt"
python3 cli.py corrupt $1 corrupted.txt

for ((i=0;i<$n_times;i++))
do
	echo "append new corrupted data at the end of corrupted.txt"
	python3 cli.py corrupt -e $3 $1 >> corrupted.txt
done