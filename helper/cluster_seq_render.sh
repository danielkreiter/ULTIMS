for ((z=-${10}; z<${10}; z++)); do
    fsleyes render -cg -yh -xh -p 3 -wl $6 $7 $(echo "$8 + $z" | bc -l) -sp voxel -xz $9 -yz $9 -zz $9 -sz 1024 1024 -of "cluster_frames/$5_slice_$(printf "%02d" $(echo "${10} + $z" | bc -l)).png" $1 -ot volume "$2" -ot mask -o -w 1 -mc 1 0 0 "$3" -ot mask -o -w 1 -mc 0 1 0 "$4" -ot mask -o -w 1 -mc 0 0 1
done
