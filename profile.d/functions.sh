symlink2hardlink(){
    find -type l -exec bash -c 'ln -f "$(readlink -m "$0")" "$0"' {} \;
}
conda ()
{
    \local cmd="${1-__missing__}";
    case "$cmd" in
        activate | deactivate)
            __conda_activate "$@"
        ;;
        install | update | upgrade | remove | uninstall)
            __conda_exe "$@" || \return;
            __conda_reactivate
        ;;
        *)
            __conda_exe "$@"
        ;;
    esac
}

docker_run ()
{
    docker run -i -t -v /home:/home -v /opt:/opt $1 bash
}

grepc ()
{
    \grep --color=auto -r --include=\*.{c,cu,h,cpp,hpp} --exclude="cmocka_*.*" "$@" *
}
greph ()
{
    \grep --color=auto -r --include="*.[h]" "$@" *
}
grepm ()
{
    \grep --color=auto -r --include="*.[m]" "$@" *
}
grepm_var ()
{
    find * -name \*.m -print0 | xargs -0 egrep "[^A-Za-z_]$1[^_A-Za-z0-9]" | cut -d '%' -f 1 | grep --color=auto "$1"
}
gv ()
{
    /usr/bin/gv -watch $@ &
}
gvim ()
{
    if ! /bin/gvim --serverlist | grep --color=auto GVIM; then
        /bin/gvim --servername GVIM;
    fi;
    if [[ -n $1 ]]; then
        /bin/gvim --servername GVIM --remote-tab "${@}";
    fi
}
function iconv_cn_inplace(){
    for i in "$@" ;do
	    mv "$i" "${i}.bak"
	    iconv -f cp936 -t utf-8 "${i}.bak" > "$i"
    	touch "$i"
    done
}
function sips_heic(){
    for fn in "$@" ;do
        fn2="${fn%.*}.heic"
        if [ "$fn2" = "$fn" ];then
            fn2="${fn%.*}_converted.heic"
        fi
        sips -s format heic "$fn" --out "$fn2"
        exiftool "-FileModifyDate<DateTimeOriginal" "$fn2"
        trash "$fn"
    done
}

sedc ()
{
    find . -name \*.[ch]\* -print0 | xargs -O sed -i "$@"
}
ssh ()
{
#    . ~/work/scripts/profile.d/keychain.sh
    echo lastpwd=\"$(pwd)\" > ~/.bash_lastpwd;
    /usr/bin/ssh $*
}

vnc ()
{
    if [ "$1" != "$HOSTNAME" ]; then
        args="-via $1";
    else
        args="";
    fi;
    vncviewer -nojpeg -passwd ~/.vnc/passwd $args localhost:1
}
