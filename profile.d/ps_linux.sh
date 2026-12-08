#!/bin/sh

if [ "$PS1" ]; then
    case $TERM in
        xterm* | rxvt)
                if [ -e /etc/sysconfig/bash-prompt-xterm ]; then
                        PROMPT_COMMAND=/etc/sysconfig/bash-prompt-xterm
                else
                #PROMPT_COMMAND='echo -ne "\033]0;${HOSTNAME%%.*}:${PWD/#$HOME/~}\007"'
                #PROMPT_COMMAND='echo -ne "\033]0;${HOSTNAME:0:3}:${PWD:${#PWD}-20}\007"'
                    PROMPT_COMMAND='echo -ne "\033]0;${HOSTNAME:0:3}:${PWD/*\/}\007"'
                fi
                ;;
        screen)
                if [ -e /etc/sysconfig/bash-prompt-screen ]; then
                    PROMPT_COMMAND=/etc/sysconfig/bash-prompt-screen
                else
                    PROMPT_COMMAND='echo -ne "\033_${USER}@${HOSTNAME%%.*}:${PWD/#$HOME/~}\033\\"'
                fi
                ;;
        *)
                [ -e /etc/sysconfig/bash-prompt-default ] && PROMPT_COMMAND=/etc/sysconfig/bash-prompt-default
            ;;
    esac
    # Turn on checkwinsize
    shopt -s checkwinsize
    shopt -s cdspell
    complete -d cd
    case "$HOSTNAME" in 
	geforce)
	    HOSTCOLOR="01;31m"
	    ;;
	maxwell)
	    HOSTCOLOR="01;35m"
	    ;;
	*)
	    HOSTCOLOR="01;32m"
	    ;;
    esac
    #PS1="\[\033[${HOSTCOLOR}\]\h\[\033[00;33m\][\t]\[\033[00;34m\]:\w\n\\$\[\033[00m\]"
    PS1="\[\033[${HOSTCOLOR}\]\h\[\033[00;34m\]:\w\n\\$\[\033[00m\]"
fi
