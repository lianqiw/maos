export SHELLNAME=`ps -p $$ -o comm=`

pathmunge () {
    case $SHELLNAME in
    *zsh)
        orig="${(P)1}"
    ;;
    *bash)
        orig="${!1}"
    ;;
    *)
    	return
    esac
    case $1 in
    *PATH)
        sep=":"
        if [ ! -d "$2" ] ; then
            return
        fi
        ;;
    *)
        sep=" "
    esac

    case "${sep}$orig${sep}" in
        *${sep}$2${sep}*) #check for existence
            ;;
        *)
            if [ "$3" = "after" ] ; then
                export ${1}="${orig}${sep}${2}"
            else
        		export ${1}="${2}${sep}${orig}"
            fi
    esac
}
