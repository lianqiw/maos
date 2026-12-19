#MY_CHECK_CLUSTER: detect a cluster with its own job scheduling. Sets cluster to its name (empty if not found).
#A client command alone (e.g., qsub) is not enough as it may be installed without a cluster. Instead, look for
#1) the environment of a running batch job, 2) the configuration of the job scheduler, or 3) a working job scheduler.
AC_DEFUN([MY_CHECK_CLUSTER],[
	AC_MSG_CHECKING([for cluster job scheduling])
	cluster=""
	#1) configure runs inside a batch job
	if test -n "$SLURM_JOB_ID" ;then
		cluster="Slurm"
	elif test -n "$PBS_JOBID" ;then
		cluster="PBS"
	elif test -n "$LSB_JOBID" ;then
		cluster="LSF"
	elif test -n "$SGE_ROOT" -a -n "$JOB_ID" ;then
		cluster="SGE"
	elif test -n "$_CONDOR_JOB_AD" ;then
		cluster="HTCondor"
	elif test -n "$FLUX_URI" ;then
		cluster="Flux"
	elif test -n "$OAR_JOB_ID" ;then
		cluster="OAR"
	fi
	#2) the configuration files of the job scheduler
	if test -z "$cluster" ;then
		for fn in "$SLURM_CONF" /etc/slurm/slurm.conf /etc/slurm-llnl/slurm.conf /usr/local/etc/slurm.conf /opt/slurm/etc/slurm.conf ;do
			if test -n "$fn" && test -f "$fn" ;then cluster="Slurm"; break; fi
		done
	fi
	if test -z "$cluster" ;then
		for fn in /etc/pbs.conf /var/spool/pbs/server_name /var/spool/torque/server_name ;do
			if test -f "$fn" ;then cluster="PBS"; break; fi
		done
	fi
	if test -z "$cluster" ;then
		if test -n "$LSF_ENVDIR" && test -f "$LSF_ENVDIR/lsf.conf" || test -f /etc/lsf.conf ;then
			cluster="LSF"
		elif test -n "$SGE_ROOT" && test -f "$SGE_ROOT/${SGE_CELL:-default}/common/act_qmaster" ;then
			cluster="SGE"
		elif test -n "$CONDOR_CONFIG" && test -f "$CONDOR_CONFIG" || test -f /etc/condor/condor_config ;then
			cluster="HTCondor"
		elif test -f /etc/oar/oar.conf ;then
			cluster="OAR"
		fi
	fi
	#3) a working job scheduler (e.g., Slurm in configless mode). Only with timeout so that configure cannot hang.
	if test -z "$cluster" && command -v timeout >/dev/null 2>&1 ;then
		if command -v sinfo >/dev/null 2>&1 && timeout 10 sinfo -h >/dev/null 2>&1 ;then
			cluster="Slurm"
		elif command -v lsid >/dev/null 2>&1 && timeout 10 lsid >/dev/null 2>&1 ;then
			cluster="LSF"
		elif command -v qstat >/dev/null 2>&1 && timeout 10 qstat -B >/dev/null 2>&1 ;then #PBS server status
			cluster="PBS"
		fi
	fi
	AC_MSG_RESULT([${cluster:-no}])
])
