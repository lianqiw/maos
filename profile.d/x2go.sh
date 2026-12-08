function x2go_display(){
disp=`pgrep -u $USER -a x2goagent |cut -d ':' -f 2`
if [ -z "$DISPLAY" -a -n "$disp" ];then
    export DISPLAY=:$disp
fi
}
