#!/bin/sh
function convert_size()
{
    unit=(B K M G T)
    ct=1;
    size=$1
    while [ $size -ge 1024 ];do
	size1=$((size/1024))
	size2=$((size-$((size1*1024))))
	size=$size1
	ct=$((ct+1))
    done
    echo -n ${size1}${unit[$ct]}_${size2}${unit[$((ct-1))]}
}


while [ $# -gt 0 ];do
    rss=$(ps -p $1 -o rss --noheading)
    size=$(ps -p $1 -o size --noheading)
    vsize=$(ps -p $1 -o vsize --no-heading)
    if [ ${#size} -eq 0 ];then
	exit
    fi
 echo $1: "rss:" $(convert_size $rss) "size:" $(convert_size $size) "vsize:" $(convert_size $vsize)
    shift
done