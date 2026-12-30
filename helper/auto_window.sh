read LOW HIGH <<< $(fslstats $3 -p $1 -p $2)
echo $LOW
echo $HIGH
fslmaths $3 -sub $LOW -div $(echo "$HIGH - $LOW" | bc -l) -mul 1000 -thr 0 -uthr $5 $4
