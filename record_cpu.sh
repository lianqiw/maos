#!/bin/sh
if [ $# -lt 2 ];then
    /usr/bin/setsid $0 $1 -- 1>/dev/null 2>&1  & 
exit 0
fi

FILE=${1}.cpu
if [ ! -f /proc/$1/stat ];then
    exit
fi
ct=0
echo "">$FILE
last=$(awk '{print $14+$15}' /proc/$1/stat)
sleep 0.5s
while [ 1 ] ;do
cur=$(awk '{print $14+$15}' /proc/$1/stat)
echo $((cur-last))>>$FILE
last=$cur
ct=$((ct+1))
if [ $ct -gt 1000 ] ;then
    exit
else
    sleep 0.5s
fi
done

