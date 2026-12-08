#!/bin/sh
alias jupyter_clear_output='jupyter nbconvert --clear-output --inplace '
alias drawers=drawres
alias clean='rm ./\#*\# ./*\~ ./.[a-zA-Z]*\~ -rfv'
alias cmake-kde='cmake -DCMAKE_INSTALL_PREFIX=`kde4-config --prefix`'
alias config32="./configure --build=x86_64-redhat-linux-gnu --host=x86_64-redhat-linux-gnu --target=i686-redhat-linux-gnu --prefix=$HOME/.local"
alias config_fftw='CC=icc sh configure --enable-shared --enable-sse2 --enable-threads --prefix=/tmp/fftw'
alias cp='/bin/cp -i'
alias dc=cd
alias diff_ebuild='diff -Naur '
alias du1='du  --max-depth=1'
alias grep='grep --color=auto'
alias gcc-cairo='gcc -Wall -pedantic -g -I/usr/X11R6/include `pkg-config --cflags cairo`  `pkg-config --libs cairo` -L/usr/X11R6/lib -lX11'
alias gcc-gtk='gcc -Wall -pedantic -g  `pkg-config --cflags gtk+-2.0`  `pkg-config --libs gtk+-2.0`  -export-dynamic '
alias gcc-mkl='gcc -L/opt/intel/mkl/10.0.1.014/lib/em64t -lmkl_intel_lp64 -lmkl_intel_thread -lmkl_core -lguide -lpthread  -lm  -I/opt/intel/mkl/10.0.1.014/include/'
alias gcc-mkl-ilp='gcc -DMKL_ILP64 -L/opt/intel/mkl/10.0.1.014/lib/em64t -lmkl_intel_ilp64 -lmkl_intel_thread -lmkl_core -lguide -lpthread  -lm  -I/opt/intel/mkl/10.0.1.014/include/ '
alias gvposter='gv --watch --scale=-5'
alias id3=mid3v2
alias import='import -page +0+0'
alias laos='cd /home/lianqiw/work/laos/LAOS_DEV'
alias less="less -r"
alias ll='ls -lG --color'
alias lprmono='/usr/bin/lpr -P toshiba2_mono -o Finisher=Staple1 -o PageSize=Letter -o Duplex=DuplexNoTumble -o OutputTray=Bin2 -o Stapling=UL'
alias lpr='/usr/bin/lpr -Ptoshiba2 -o Finisher=Staple1 -o PageSize=Letter -o Duplex=DuplexNoTumble -o OutputTray=Bin2 -o Stapling=UL'
alias ls='ls -v --color'
alias lsd='ls -v -d '
alias m2005='matlab2005 -nodesktop -nosplash ' 
alias m2008='matlab2008a -nodesktop -nosplash '
alias matlab='\matlab -nodesktop -nosplash '
#alias man='LANG=en_US man'
alias mkae="make"
alias mkisofs='/usr/bin/mkisofs -r -J -l -d -allow-multidot -allow-leading-dots -no-bak -v '
alias mp3fixid3do='mid3iconv  -d -e gbk '
alias mp3fixid3='mid3iconv -p -d -e gbk '
alias mp3titlefromfile='for i in *3;do title=${i/.mp3/};title=${title:3};echo $title; mid3v2 -t "$title" "$i";done'
alias mp3tracknofromfile='for i in *3;do title=${i/.mp3/};title=${title:0:2};echo $title;mid3v2 -T $title "$i";done'
alias mroe="more"
alias mrxvt='LANG=POSIX LC_ALL=POSIX /usr/bin/mrxvt'
alias mvf='/bin/mv'
alias mv='mv -i'
alias nano='nano -w'
alias open=xdg-open
alias rm='rm -I --one-file-system -v'
#alias trash='gvfs-trash'
alias vbstart="VBoxHeadless -startvm Winxp &"
alias VM_XP='VBoxManage startvm xp'
alias vncdelphinus='vnc delphinus'
alias vncopteron='vnc opteron'
alias vncorion='vncviewer orion'
alias vnccassiopeia='vnc cassiopeia'
alias vncpoweredge='vnc poweredge'
alias vncgeforce='vnc geforce'
#alias vncconfig='/opt/TurboVNC/bin/tvncconfig'
#alias vncserver='/opt/TurboVNC/bin/vncserver -dpi 96 -geometry 1920x1200 '
#alias vncserver_1280='vncserver  -geometry 1280x980 -dpi 96  '
#alias vncserver_1440='vncserver  -geometry 1435x840 -dpi 96 '
#alias vncserver_1920='vncserver  -geometry 1860x1020 -dpi 96 '
alias vncserver_x509='/opt/TurboVNC/bin/vncserver -x509cert $HOME/Documents/x509/server.crt -x509key $HOME/Documents/x509/server.key -SecurityTypes x509none '
alias vncserver='/opt/TurboVNC/bin/vncserver '
#alias vnctaurus='vnc taurus'
alias wgetall='wget --restrict-file-names=nocontrol -r -l1 -H -t1 -nd -N -np '
alias wgeturl='wget --restrict-file-names=nocontrol -r -p -k -np '
alias winecfg='env WINEARCH=win32 WINEPREFIX=~/.wine winecfg'
alias wine='LANG=zh_CN.UTF-8 LC_CTYPE=zh_CN.UTF-8 LIBGL_DRIVERS_PATH=/usr/lib32/xorg/modules/dri WINEARCH=win32 WINEPREFIX=~/.wine wine '
alias winetricks='env WINEARCH=win32 WINEPREFIX=~/.wine winetricks'
alias x11vnc='DISPLAY=:0 x11vnc -display :0 -rfbauth ~/.vnc/passwd ' #-ncache 10 '
alias x11vnc_lightdm='DISPLAY=:0 x11vnc -display :0 -auth /var/run/lightdm/lianqiw/xauthority '
#cdrecord dev=ATA:1,1,0 cd.iso
#cdrecord -scanbus
#equery list gnome |grep gnome |sed -s 's/-[0-9].*//g' 
#mkisofs -RJ -o image.iso /burndirectory/ 
# Put your fun stuff here.
#sample: grep [.]hsurf will only find .hsurf
#Suitable for title like "01 a.mp3"
#Tips:
#wodim dev=/dev/scd1 a.iso
#wodim --devices
#xfconf-query -c xfce4-session -p /startup/ssh-agent/enabled -t bool -s true --create

alias vncnaoc='vncviewer -via naoc lnode01:1'
alias ec='emacsclient'
alias git-diff='git difftool --tool=meld --dir-diff'
alias git-show='git show --stat --oneline '
alias sudo='env LD_PRELOAD= /usr/bin/sudo'
alias su='env LD_PRELOAD= /bin/su'
alias mount='env LD_PRELOAD= /bin/mount'
alias xsetmouse='xset m 1/1 0' #disable mouse acceleration for vnc in ip kvm to work.

alias ipython='pipenv run ipython'

alias jupyter_drop_output='jupyter nbconvert --ClearOutputPreprocessor.enabled=True --inplace'
