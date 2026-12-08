
#for TMT CSW
export clusterSeeds=$(ip addr |grep 'inet '|tail -n1|awk {'print $2'}|cut -d":" -f2):5552
export interfaceName=enp3s0
pathmunge PATH ~/.local/share/coursier/bin after
alias scala="cs launch scala"
