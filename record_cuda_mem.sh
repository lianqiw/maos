#!/bin/sh
if [ $# -lt 1 ];then
    /usr/bin/setsid $0 -- 1>/dev/null 2>&1  & 
exit 0
fi

FILE=cuda_mem.txt
echo "">$FILE
while [ 1 ] ;do
    a=$(nvidia-smi -q |grep 'Used GPU Memory'|cut -d ':' -f 2 |cut -d 'M' -f 1) || exit
    if [ -z ${a} ];then
	break
    fi
    echo $a
    echo $a >> $FILE
    sleep 1
done

