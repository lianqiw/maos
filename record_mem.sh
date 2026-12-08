#!/bin/sh
if [ $# -lt 2 ];then
    /usr/bin/setsid $0 $1 -- 1>/dev/null 2>&1  & 
exit 0
fi

FILE=${1}.rss
echo "">$FILE
while [ 1 ] ;do
ps -p $1  -o rss --no-heading >>$FILE || exit
sleep 1
done

