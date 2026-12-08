#dpi=$(xdpyinfo |grep resolution |cut -d ':' -f 2 |cut -d 'x' -f 1)
scale=$1
if [ -z "$scale" ];then
    scale=2
fi
if [ $scale = 2 ];then
    theme=Default-xhdpi
else
    theme=Default
fi
if true; then #method 1
    xfconf-query -c xsettings -p /Gdk/WindowScalingFactor -s $scale
    xfconf-query -c xfwm4 -p /general/theme -s $theme
    xfconf-query -c xfce4-panel -p /panels/panel-1/size -s $((10+20*$scale))
    gsettings set org.gnome.desktop.interface scaling-factor $scale
else #method 2
    xfconf-query -c xsettings -p /Xft/DPI -s $((96*scale)) 
    export GDK_SCALE=$scale
fi

