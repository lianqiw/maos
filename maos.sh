#!/bin/sh
#Usage:
#edit src/comp to match your configuration
#Use maos.sh to compile maos for each host. Make sure the respective bin folder is in the path.

#Pre-requisits
#For each machine, the suitable CUDA version is install in /usr/local/cuda
#For legacy GPUs in centos 8, older compiler has to be used. Set MAOS_CC to the corresponding compiler.
#ansible is setup to cover all

#. ~/.local/profile.d/keychain.sh
if [ "$1" != "pssh" ]; then
    eval $0 pssh $* #localhost first to avoid configure conflict.
    if which pssh 1>/dev/null 2>&1 ;then
        pssh -h ~/.aos/hosts -t0 -- "$0 pssh $*"
    else
        echo 'pssh is not available' 
    fi
    exit
else 
    shift
fi

src=$HOME/work/programming/aos      #source directory
comp=$HOME/work/aos/comp/optim/ #compiled directory
cd $comp >/dev/null 2>&1 || mkdir -p $comp && cd $comp || exit 1
echo Using $(pwd)
case "$1" in
clean)
    make clean
    rm -rf cuda/.deps/*
    ;;
config)
    $src/configure 
    ;;
*)
    make >/dev/null || $src/configure >/dev/null && make >/dev/null
    ;;  
esac

