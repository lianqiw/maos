#Usage of keychain is obsoleted given the systemd user ssh-agent service
#The following is only needed in rhel9 when the sock is not properly set
if [ -z "$SSH_AUTH_SOCK" -o ! -S "$SSH_AUTH_SOCK" ] && [ -S /run/user/$UID/ssh-agent.socket ]; then
    export SSH_AUTH_SOCK=/run/user/$UID/ssh-agent.socket
fi
