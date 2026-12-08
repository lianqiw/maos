export CUDA_CACHE_MAXSIZE=1000000000
export MAKEFLAGS="-j" 

if [ $HOSTNAME = geforce -o $HOSTNAME = libra ];then
    export MAOS_CC=clang
fi
export MAOS_DRAWRES_HI=0
export MAOS_LOG_LEVEL=1
export MAOS_AOLIB=$HOME/work/maos/optim/bin/aolib.so
export MAOS_DEFAULT="keck_lgs.conf"
if [ x$HOSTNAME = xgeforce ];then
    export MAOS_GPU_DISABLE_7=1
fi
export MAOS_PARALLEL=1
pathmunge PATH $HOME/work/maos/src/scripts after
pathmunge PATH $HOME/work/maos/optim/bin after
#pathmunge PYTHONPATH $HOME/work/maos/src/scripts
