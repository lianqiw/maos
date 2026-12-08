#!/bin/bash
#2022-02-01: always compile new clone.
unset MAKEFLAGS #parallel build are not supported
export NRTC_USE_SUBMODULES=1 
new_build=0
cd ~/tmtsoftware/nrtc/
curpath=$(pwd)
fnlog=$curpath/nrtc.log
export CFLAGS="-Wno-format-truncation -Wno-cast-function-type -Wno-unused-const-variable -Wno-unused-function"
log(){
    echo "$(date): $@" | tee -a $fnlog
}
logerr(){
    log "$@"
    exit 1
}
export -f log
log "starting RTC New build\n" 

build_status=0
fd=nrtc_$(date +%Y%m%d)
fd0=$fd
count=0
while [ -d $fd ];do
    count=$((count+1))
    fd=${fd0}_$count
done
git clone --filter=tree:0 git@github.com:/tmtsoftware/nrtc $fd || logerr "git clone failed"
test -s nrtc_last && rm $(readlink nrtc_last) && rm nrtc_last
mv nrtc_latest nrtc_last
ln -s $fd nrtc_latest
cd $fd || logerr "cd to $fd failed"

if [ ! -d external/heart/Makefile ];then
    sed -i 's|https://libwebsockets.org/repo/libwebsockets|https://github.com/warmcat/libwebsockets|g' gitmodules.release .gitmodules
    git submodule init || logerr "git submodule init failed"
    git submodule update || logerr "git submodule update failed"
fi
(
    cd external/libwebsockets
    git checkout remotes/origin/v4.3-stable
    mkdir build && cd build && cmake .. -DLWS_WITH_SSL=OFF && make
  
)
#2022-06-14: skip a filed component test during iteration 26
#sed -i 's/comptest_scaoTemplatePipelineValidate.py//' external/heart/source/template/test/coverage/src/Makefile
#sed -i 's/daoErr_t daoAssert_errors/extern daoErr_t daoAssert_errors/g' external/daoinsw/source/util/include/daoAssert.h
#sed -i 's/^hrtStatus_Publish_t/extern hrtStatus_Publish_t/g' external/heart/include/hrtStatusHandler.h
make external  2> >(tee external.err) 1> >(tee external.make) && log "make external success"|| logerr "make external failed"
make 2> >(tee nrtc.err) 1> >(tee nrtc.make) && log "make rtc success" || logerr "make rtc failed"
rsync -a --delete ${curpath}/nrtc_latest/doc/ /home/www/nrtc/doc/ && chmod o+rX /home/www/nrtc -R
mkdir -p /home/www/heart/doc/
rsync -a --delete ${curpath}/nrtc_latest/external/heart/doc/ /home/www/heart/doc/ && chmod o+rX /home/www/heart -R
mkdir -p /home/www/daoinsw/doc/
rsync -a --delete ${curpath}/nrtc_latest/external/daoinsw/doc/ /home/www/daoinsw/doc/ && chmod o+rX /home/www/daoinsw -R

log "finished"

#NOTES
#To fix priority issues, install realtime-setup package and add user to realtime group
