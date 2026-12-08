#to change shell: chsh -s /bin/bash
if [ -n "$ZSH_VERSION" ]; then
    #Replaced iterm2 binding of HOME to ESC+OH or EN to ESC+OF
    bindkey '\e[H'    beginning-of-line
    bindkey '\e[F'    end-of-line
    ## Addition of the history file
    #setopt APPEND_HISTORY
    ## Ignore all repetitions of commands
    unsetopt HIST_IGNORE_ALL_DUPS
    ## Do not display duplicates
    setopt HIST_FIND_NO_DUPS
    ## Do not store duplicates
    setopt HIST_IGNORE_DUPS
    ## Delete empty lines from history file
    setopt HIST_REDUCE_BLANKS
    ## Ignore a record starting with a space
    setopt HIST_IGNORE_SPACE
    ## Do not add history and fc commands to the history
    setopt HIST_NO_STORE
    ## Remove addition of executable files by = cmd
    setopt NO_EQUALS
    #setopt NO_INTERACTIVE_COMMENTS
    #setopt NO_BAD_PATTERN
    #setopt NO_GLOB #if set, disable * glob
    setopt nonomatch #avoid no match error
    export PS1=$'%F{green}%m%f[%*]:%F{blue}%~%f\n$'
    autoload -Uz bracketed-paste-magic
    zle -N bracketed-paste bracketed-paste-magic
    unset HISTFILE
elif [ -n "$BASH_VERSION" ]; then
    #Replaced iterm2 binding of HOME to ESC+OH or EN to ESC+OF
    bind '"\e[H"    beginning-of-line'
    bind '"\e[F"    end-of-line'
    export PS1="\[\033[00;32m\]\h\[\033[00;33m\][\t]\[\033[00;34m\]:\w\n$\[\033[00m\]"
    export HISTCONTROL=ignoreboth:erasedups
    export HISTIGNORE="&:[ ]*:history:fc"
    set -o history
fi
export HISTSIZE=5000
unset HISTFILE
