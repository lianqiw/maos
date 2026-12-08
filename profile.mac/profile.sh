#For bash, .proile is not read if .bash_profile exists.
#.bashrc is not automatically sourced for login shell
#The zsh files are loaded in the following order
#.zshenv → [.zprofile if login] → [.zshrc if interactive] → [.zlogin if login] → [.zlogout sometimes]
umask 0077
[ -f "$HOME/.bashenv" ] && source "$HOME/.bashenv"
export COPYFILE_DISABLE=1
export BASH_SILENCE_DEPRECATION_WARNING=1
export MAOS_SRC="$HOME/work/maos/src"
export MAOS_AOLIB="$HOME/work/maos/optim/bin/aolib.so"
export MAOS_LOG_LEVEL=0
export MAOS_MEM_DEBUG=0
export MAOS_DEFAULT="mcao_lgs.conf"
export TEXINPUTS=:/Users/lianqiw/Wang/Latex/Lib:
export BIBINPUTS=:/Users/lianqiw/Wang/Latex/Lib:
export PIPENV_PIPFILE=$HOME/.local/share/pipenv/Pipfile
export MAKEFLAGS="-j"
#export all_proxy=socks5://localhost:1080
#in-compatibilites between zsh and bash
#- indirect variable substitution: ${(P)var} vs ${!var}
#- setopt vs HISTCONTROL
#- PS1 format
#- zsh does not support +=
#- zsh requires quote around some URLs

#If ALTERNATE_EDITOR is an empty string, then emacsclient starts emacs in daemon mode
#export ALTERNATE_EDITOR=
. ~/work/shell/profile.d/pathmunge.sh
#host=$(tr '[:upper:]' '[:lower:]' <<< ${HOSTNAME/.*})
if [ -d /opt/homebrew ] ;then
    pathmunge PATH /opt/homebrew/bin
    pathmunge PATH /opt/homebrew/sbin
    pathmunge MANPATH /opt/homebrew/share/man
    pathmunge INFOPATH /opt/homebrew/share/info
    pathmunge LD_LIBRARY_PATH /opt/homebrew/lib
    pathmunge LDFLAGS "-L/opt/homebrew/lib"
    pathmunge CPPFLAGS "-I/opt/homebrew/include"
    #pathmunge PKG_CONFIG_PATH /opt/homebrew/lib/pkgconfig

    export PGDATA=/opt/homebrew/var/postgres
fi
pathmunge PATH $HOME/.local/bin
pathmunge PATH $HOME/.local/scripts
pathmunge PATH $HOME/work/maos/optim/bin/
pathmunge PATH $HOME/Library/Python/3.9/bin
#pathmunge PYTHONPATH $HOME/work/python

if [ -n "$BASH_VERSION" ]; then
    . ~/.bashrc #bash does not load .bashrc for login shell
fi
