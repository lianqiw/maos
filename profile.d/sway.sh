
function sway_setup(){
    pathmunge LIBRARY_PATH $HOME/.local/sway/lib
    pathmunge PKG_CONFIG_PATH $HOME/.local/sway/lib/pkgconfig
    pathmunge PKG_CONFIG_PATH $HOME/.local/sway/usr/local/lib64/pkgconfig
    export DESTDIR=$HOME/.local/sway
}
function sway_launch(){
    export LD_LIBRARY_PATH=$HOME/.local/sway/usr/local/lib64/
    pathmunge PATH $HOME/.local/sway/bin
    pathmunge PATH $HOME/.local/sway/usr/local/bin
    sway &
    wayvnc 0.0.0.0:10
}
alias wayvnc_launch='LD_LIBRARY_PATH=$HOME/.local/sway/usr/local/lib64/:$HOME/.local/sway/lib ~/.local/sway/usr/local/bin/wayvnc'
alias sway_headless='LD_LIBRARY_PATH=$HOME/.local/sway/usr/local/lib64/:$HOME/.local/sway/lib WLR_BACKEND=headless WL_LIBINPUT_NO_DEVICES=1 ~/.local/sway/usr/local/bin/sway'
