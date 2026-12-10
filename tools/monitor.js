"use strict"; //every variable need to be defined
window.port = '';
window.pcol = "ws://";
window.hcol = "http://";
const iconName = {0:"❓", 1: "🔴", 2: "🕒", 3: "🆕", 4: "🕒", 11: "✅", 12: "❌", 13: "❌", 14: "❌", 15: "❌" };
//Notice: 
//Always define Components outside of App.
//Components defined within App() will always be rerendered when App() renders. Move it outside to avoid.
//Components must start with Capital letter
//Notice that the state variables do CHANGE at every re-rendering. It just does not change within a rendering call.
//Use useRef to avoid capturing a stale state variable in closure.
//State variable can only be used in 2 places: 1) in rendering jsx 2) in useEffect with variable as depency. In all other places, use current from useRef
//import {get_hostname, split_hostname} from "utils.js"; //ES Module imports
//import {DrawDaemon} from "drawdaemon.js";
window.now = () => `[${new Date().toLocaleString()}]`;
/*
function saveHost(hostname) {//add a host to localStorage.hosts
  if (!hostname) return;
  const hosts = [...new Set(localStorage.hosts.split(";"))];
  if (hosts.indexOf(hostname) == -1) {
    hosts.push(hostname);
    localStorage.hosts = hosts.filter((v) => v.length > 0).join(";");
    console.log(now(), "localStorage.hosts:", localStorage.hosts);
  }
}*/
function sec2str(seconds){
  seconds = Math.floor(seconds);

  const hours = Math.floor(seconds / 3600);
  const minutes = Math.floor((seconds % 3600) / 60);
  const secs = seconds % 60;
  
  if(hours>0){
    return String(hours).padStart(2, "0")+'h'+String(minutes).padStart(2, "0")
  }else{
    return String(minutes).padStart(2, "0")+':'+String(secs).padStart(2, "0")
  }
}
function step2str(step){
  const stepk=Math.floor(step/1000)
  if(stepk*1000==step){
    return stepk.toLocaleString()+'k'
  }else{
    return step.toLocaleString()
  }
}
function App() {
  const { useState, useEffect, useRef } = React;
  const [job, setJob] = useState([]);//save received jobs
  const [wss, setWss] = useState({});//save websocket connection status. true: connected, false: disconnected, undefined: removed
  const [active, setActive] = useState('');//current active host
  const [drawInfo, setDrawInfo] = useState([]);//set for draw
  //useRef are persistent and is not a new variable for every render.
  const wssRef = useRef({});//save wss information in mutatble reference.
  //window.wssRef=wssRef;//for debugging in js console
  const wssReconnectRef = useRef({});//per host retry state {delay, since, timer} after an open connection is interrupted
  const wsPendingRef = useRef({});//per host websocket that is still connecting
  const drawPrevActiveRef = useRef({});//the active tab before each drawing tab was opened (requestDraw)
  const drawOpenRef = useRef({});//drawing jobs (keys of drawInfo) with a websocket that is open or being opened. Updated by DrawDaemon.
  const jobRef = useRef(job);
  const activeRef = useRef(active);
  const [expandedCell, setExpandedCell]=useState(null); //handle row expansion
  const [selectedRows, setSelectedRows] = useState(new Set());//handle row select
  const selectedRowsRef = useRef(selectedRows);//for the keyboard handler
  const [dragging, setDragging] = useState(false);//handle dragging
  const [dragStart, setDragStart] = useState(null);//handle dragging
  const [shiftAnchor, setShiftAnchor] = useState(null);//handle shift click
  const didDrag = useRef(false);
  const tableRef = useRef(null);
  const popupRef = useRef(null);
  const [menu, setMenu] = useState(null);//for popup context menu
  const menuRef = useRef(null);//for popup context menu
  const activityLastRef = useRef(0);//time of the last ACTIVE_USED report
  const [preferUntil, setPreferUntil] = useState(0);//"Send plots here" is active until this time (ms)
  const preferUntilRef = useRef(0);//preferUntil for the websocket callbacks
  useEffect(() => { preferUntilRef.current = preferUntil; }, [preferUntil]);
  const preferTimerRef = useRef(null);
  //const fullName = useRef({});//full hostname.
  const [hosts, setHosts]=useState(()=>{
    const hostname = get_hostname();
    const host = split_hostname(hostname);
    const savedHosts = localStorage.getItem("savedHosts");
    return savedHosts?JSON.parse(savedHosts):{
      [host]:hostname
    }
  })
  const rempx = parseFloat(getComputedStyle(document.documentElement).fontSize);
  const [widths, setWidths] = useState(()=>{
    const savedWidth = localStorage.getItem("savedWidth");
    const pageWidth=document.documentElement.clientWidth;
    const defaultWidth={//for resizeable column
    "Time": rempx*7.5,
    "Host": rempx*5,
    "PID": rempx*4,
    "Start Dir": Math.max(pageWidth*0.1, rempx*10),
    "Out Dir": Math.max(pageWidth*0.1, rempx*10),
    "▹":rempx*1.2,
    "Low": rempx*4,
    "High": rempx*4,
    "Step": rempx*3,
    " ":rempx*1.2,
    "Progress":rempx*10
    }
    const width=savedWidth?JSON.parse(savedWidth):{}
    return {...defaultWidth, ...width};
  })
  //useEffect(()=>{//Effect function runs after React updates the DOM.
  //Reconnection: only after an open connection is interrupted, not when the first connection fails. The
  //tries are spaced 1, 2, 4, ... up to RECONNECT_MAX_DELAY seconds, for RECONNECT_MAX_TIME ms at most;
  //after that (or for a host that never connected) clicking the red dot connects.
  const RECONNECT_MAX_DELAY = 60;
  const RECONNECT_MAX_TIME = 3600 * 1000;
  function cancelReconnect(host) {//stop retrying host
    const r = wssReconnectRef.current[host];
    if (r && r.timer) clearTimeout(r.timer);
    delete wssReconnectRef.current[host];
  }
  function scheduleReconnect(host) {//try to connect host again after the current delay
    const r = wssReconnectRef.current[host];
    if (!r) return;
    if (Date.now() - r.since > RECONNECT_MAX_TIME) {
      console.log(now(), `Monitor stops trying to reconnect to ${host}`);
      cancelReconnect(host);
      return;
    }
    console.log(now(), `Monitor will try to reconnect to ${host} in ${r.delay} seconds`);
    r.timer = setTimeout(() => {
      r.timer = null;
      if (!connect(host, true)) scheduleReconnect(host);//the websocket cannot be created
    }, r.delay * 1000);
    r.delay = Math.min(r.delay * 2, RECONNECT_MAX_DELAY);//exponential backoff
  }
  //Open the monitor websocket (maos-monitor-protocol) to the scheduler of host. Returns false if it cannot be
  //created, true otherwise (including when it is already open). The scheduler sends text messages, each terminated
  //by $ (; in the older format), with fields separated by &:
  //  pid&PATH&command line: the start directory, arguments, and -o output directory of the job are extracted.
  //  pid&STATUS&pidnew&status&start time&errhi&errlo&iseed&nseed&isim&nsim&rest&tot&step time: status 14 removes the job.
  //  id&DRAW: open a drawing tab for maos pid (>0) or the drawing id of a waiting draw() request (<=0).
  //A job is matched by PID and host. A connection that was open and closes is retried with exponential
  //backoff (scheduleReconnect); retry is true for those tries. Any other call stops pending retries.
  function connect(host, retry) {
    if (!host || host.length == 0) return false;
    var hostname=hosts[host]
    if(!hostname) return false;
    if (hostname.indexOf(':') == -1 && port!=='') {
      hostname += port;
    }
    let ws;
    if (!retry) cancelReconnect(host);
    if (wssRef.current[host] && wssRef.current[host].readyState === WebSocket.OPEN) {
      return true;//no need to setup event handlers again
    }
    if (wsPendingRef.current[host]) {
      return true;//already connecting
    }
    try {
      ws = new WebSocket(ws_url(hostname), "maos-monitor-protocol");
    } catch (err) {
      console.log(now(), `Monitor cannot create WebSocket to ${host}:`, err);
      return false;
    }
    wsPendingRef.current[host] = ws;

    ws.onopen = () => {
      console.log(now(), `Monitor connected to ${host}`);
      if (wsPendingRef.current[host] === ws) delete wsPendingRef.current[host];
      ws.binaryType = 'arraybuffer';
      //saveHost(hostname);//save to localStorage only after successful connection.
      //fullName.current[host] = hostname;//for translation from host to hostname
      wssRef.current[host] = ws;//save the ws object only after successful connection.
      setWss((oldVal) => ({ ...oldVal, [host]: true }));
      cancelReconnect(host);//connected: no more retries
      setActive((oldVal) => oldVal ? oldVal : host);
      setJob((oldVal) => oldVal.filter((v) => v.Host != host));//remove jobs of the host
      if (preferUntilRef.current > Date.now()) {//e.g., the scheduler restarted: it learns "Send plots here" again
        sendActivity(ACTIVE_PREFER, host);
      } else if (document.visibilityState === "visible" && document.hasFocus()) {
        sendActivity(ACTIVE_USED, host);//the newly connected scheduler learns that this monitor is in use
      } else if (document.visibilityState !== "visible") {
        sendActivity(ACTIVE_HIDDEN, host);//not asked for plots while another monitor is visible
      }
    };
    ws.onclose = (event) => {
      console.log(now(), `Monitor disconnected from ${host} (code ${event.code}${event.reason ? ' ' + event.reason : ''}, ${event.wasClean ? 'clean' : 'not clean'})`);
      const wasOpen = wssRef.current[host] === ws;
      if (wasOpen) delete wssRef.current[host];//websocket cannot be reused.
      if (wsPendingRef.current[host] === ws) delete wsPendingRef.current[host];
      setWss((oldVal) => ({ ...oldVal, [host]: oldVal[host] === undefined ? undefined : false }))//undefined: remove. we keep ws for reconnction
      if (wasOpen) {//an open connection is interrupted: retry
        wssReconnectRef.current[host] = { delay: 1, since: Date.now(), timer: null };
        scheduleReconnect(host);
      } else if (wssReconnectRef.current[host] && !wssReconnectRef.current[host].timer) {//a retry failed: keep trying
        scheduleReconnect(host);
      } else {
        console.log(now(), `Monitor cannot connect to ${host}; click the red dot to try again`);
      }
    };
    ws.onerror = (err) => {
      console.log(now(), `Monitor connection error from ${host}: `, err);
    };
    ws.onmessage = (event) => {
      if (typeof event.data === "string") {//instanceof does not work for string
        var j;
        if (event.data.indexOf('$') != -1) {
          j = event.data.split('$'); //newer format to avoid conflict with actual data.
        } else {
          j = event.data.split(';');
        }
        for (let ij = 0; ij < j.length; ij++) {
          if(j[ij].length==0) continue;
          const i = j[ij].split('&');
          var newdata;
          if (i.length>=2 && i[1]=='DRAW'){
            requestDraw(host, i[0]);
            //console.log(now(), "Answer drawing for "+i[0])
            continue;//skip setJob
          }else if (i.length >= 3 && i[1]==='PATH') {//0: pid, 1: PATH, 2: path+args
            if (i.length > 3) i[2] = i.slice(2).join('&');//the command line contains &
            let startdir = "";
            const ip = i[2].indexOf(" ");
            if (ip != -1) {
              startdir = i[2].substring(0, ip)+" ";
              i[2] = i[2].substring(ip);
            }
            const io = i[2].lastIndexOf("-o");
            let dirout = "";
            if (io != -1) {
              dirout = " -o "+i[2].substring(io + 2).trim().split(' ')[0]+" "
              i[2] = i[2].replace(/[ \t]+-o[ \t]+[^ \t]+/g, " ").trim();
            }
            newdata = { PID: i[0], Host: host, "Start Dir": startdir, "Arguments": i[2], "Out Dir": dirout, status: 0 };
            //newdata = { PID: i[0], Host: host, "Arguments":startdir+dirout+i[2], status: 0 };
          } else if (i.length == 14 && i[1]==='STATUS') {//0:pid, 1:STATUS, 2:pidnew, 3:status, 4:start time,5: errhi, 6:errlo, 7:iseed, 8:nseed, 9:isim, 10:nsim, 11:rest, 12:tot, 13:step timing
            i[3] = parseInt(i[3]);//status. 1: running, 2: wait, 3: started, 4: queued. 11: finished. 12: crashed. 13: to kill; 14: remove; 15: killed;
            if (i[3] != 14) {//14: remove
              i[2] = parseInt(i[2]);//pid
              i[11] = parseInt(i[11]);//remaining time
              i[12] = parseInt(i[12]);//total time
              const nostep = parseInt(i[8]) == 0 || parseInt(i[10]) == 0;//nseed or nsim is 0: no simulation step is reported.
              const icon = (nostep && i[3] == 11) ? "⏩" : iconName[i[3]];//skipped. a job that finishes within 1 second has a total time of 0.
              const frac = Math.round(100 * (i[12] == 0 ? ((i[3] == 11 && !nostep) ? 1 : 0) : 1 - i[11] / i[12])) + '%';
              let prog = nostep ? "" : i[7] + '/' + i[8] + ' ' + step2str(i[9]) + '/' + step2str(i[10])+' '+sec2str(i[3]==1?i[11]:i[12])
              if (i[5] === '0.00') i[5] = '';
              if (i[6] === '0.00') i[6] = '';
              if (i[13] === '0.000') i[13] = '';
              newdata = { PID: i[2], Host: host, Time: i[4], status: i[3]?i[3]:12, High: i[5], Low: i[6], Step: i[13], prog: prog, frac: frac, icon: icon };
            }
          } else {
            continue;//invalid data
          }
          try {
            setJob((oldValue) => {
              const ind = oldValue.findIndex((v) => v.PID == i[0] && v.Host === host);
              if (newdata === undefined){//remove
                if(ind != -1) {//found
                  return oldValue.filter((v, i) => i != ind);
                }else{
                  return oldValue;//not found
                }
              } else if (ind == -1) {//append
                return [...oldValue, newdata];
              } else {//update
                return oldValue.map((v, i) => (i === ind) ? { ...v, ...newdata } : v);
              }
            });
          } catch (err) {
            console.log(now(), { err, job: jobRef.current, newdata })
          }
        }
      } else if (event.data instanceof Blob) {//Blob is read only
        console.log(now(), "Got unexpected blob data with bytes ", event.data.size);
      } else if (event.data instanceof ArrayBuffer) {//ArrayBuffer support writing.
        console.log(now(), "Got unexpected arraybuffer data with bytes ", event.data.size);
      } else {
        console.error("Invalid data:", event.data);
      }
    };
    return true;
  }//function connect
  function removeHost(host) {//remove a host from localStorage.hosts
    if (!host) return;
    //const hostname = fullName.current[host];
    cancelReconnect(host);//prevent auto reconnection
    if (wssRef.current[host]) wssRef.current[host].close();
    if (wsPendingRef.current[host]) wsPendingRef.current[host].close();
    setWss((oldVal) => ({ ...oldVal, [host]: undefined }));//hide from list
    //const hosts = [...new Set(localStorage.hosts.split(";"))];//unique entries
    //localStorage.hosts = hosts.filter((v) => v != hostname && v.length > 0).join(";");
    //console.log(now(), "localStorage.hosts:", localStorage.hosts);
    setHosts((oldVal)=>({...oldVal, [host]: undefined}))
  }
  useEffect(() => {//run once upon mount
    /*const hostname = get_hostname();//connect current host
    if (!localStorage.hosts) localStorage.hosts = "";
    let hosts = [...new Set(localStorage.hosts.split(";"))]
    if (hosts.indexOf(hostname) == -1) {
      hosts.push(hostname);
    }
    hosts.filter((v) => v.length > 0).forEach((v) => connect(v));//connect to other hosts
    */
    (async () => {
      const { ZstdSimple, ZstdStream } = await zstdCodec.ZstdInit();
      window.ZstdSimple=ZstdSimple
      window.ZstdStream=ZstdStream
    // Now use ZstdSimple.compress(...) or ZstdSimple.decompress(...)
    })();
  }, []);

  useEffect(() => {
    jobRef.current = job;//update reference
  }, [job])

  useEffect(() => {
    activeRef.current = active;//update reference
  }, [active])
  useEffect(()=>{
    localStorage.setItem("savedWidth", JSON.stringify(widths))
  }, [widths])
  const prevHostsRef = useRef({});//hosts at the last change, to connect only the new ones
  useEffect(()=>{
    Object.keys(hosts).map(host=>{
      if(hosts[host] && !prevHostsRef.current[host]){
        connect(host)//a new host (saved ones at page load); one that failed is left alone
      }
    })
    prevHostsRef.current = hosts;
    localStorage.setItem("savedHosts", JSON.stringify(hosts))
  }, [hosts])
  //Open a drawing tab with a new websocket for pid (a maos pid, or the drawing id that maos
  //uses when it asks the scheduler for a new connection). Each request needs a new connection:
  //if the tab for pid still has one (e.g., used by another maos or left without backend), a
  //new tab host:pid#n is used instead of ignoring the request, which would make maos time out.
  function requestDraw(host, pid) {
    let job = `${host}:${pid}`;
    for (let n = 2; drawOpenRef.current[job]; n++) {
      job = `${host}:${pid}#${n}`;
    }
    drawOpenRef.current[job] = true;//until DrawDaemon reports that the connection is closed
    setDrawInfo((oldInfo) => ({ ...oldInfo, [job]: {hostname:hosts[host], jobname:job} }))
    setActive((oldVal) => { drawPrevActiveRef.current[job] = oldVal; return job; });
  }
  //Remove a drawing tab whose connection closed before any plot arrived, e.g., when another monitor
  //answered the request first. The tab that was active before it was opened becomes active again.
  function removeDraw(job) {
    setDrawInfo((oldInfo) => { const newInfo = { ...oldInfo }; delete newInfo[job]; return newInfo; });
    setActive((oldVal) => oldVal === job ? (drawPrevActiveRef.current[job] || "") : oldVal);
    delete drawPrevActiveRef.current[job];
  }
  function cmdHostPid(host, PID, cmd) {
    if (wssRef.current[host] && wssRef.current[host].readyState === WebSocket.OPEN) {
      if (cmd === "DRAW") {
        requestDraw(host, PID);
        //console.log(now(), "Initiate drawing for "+PID)
      } else if (cmd === "KILL_ASK") {
        if (window.confirm("Kill the job " + PID + "?")) cmdHostPid(host, PID, "KILL");
      } else {
        wssRef.current[host].send(PID + "&" + cmd + ";");
        console.log(now(), "Sending " + cmd + " to " + host + " for " + PID);
      }
    }
  }
  //The scheduler sends the plots requested by maos to the monitor that is in use (see
  //monitor_request_draw in scheduler.c). The values match ACTIVE_* in sys/scheduler_client.h.
  const ACTIVE_HIDDEN = 0, ACTIVE_USED = 1, ACTIVE_PREFER = 2, ACTIVE_UNPREFER = 3;
  function sendActivity(what, host) {//to one host, or to all if host is undefined
    const hosts = host === undefined ? Object.keys(wssRef.current) : [host];
    hosts.forEach((h) => {
      const ws = wssRef.current[h];
      if (ws && ws.readyState === WebSocket.OPEN) {
        ws.send(`${what}&ACTIVE;`);
      }
    });
  }
  function reportUsed(force) {//at most every 30 seconds unless forced
    const tnow = Date.now();
    if (document.visibilityState === "visible" && (force || tnow > activityLastRef.current + 30000)) {
      activityLastRef.current = tnow;
      sendActivity(ACTIVE_USED);
    }
  }
  function togglePrefer() {//"Send plots here" for one hour, replacing the choice made in other monitors, or cancel it.
    if (preferTimerRef.current) {
      clearTimeout(preferTimerRef.current);
      preferTimerRef.current = null;
    }
    if (preferUntil > Date.now()) {
      sendActivity(ACTIVE_UNPREFER);
      setPreferUntil(0);
    } else {
      sendActivity(ACTIVE_PREFER);
      setPreferUntil(Date.now() + 3600000);
      preferTimerRef.current = setTimeout(() => {//the scheduler also expires it, but later if it was sent again on reconnection
        preferTimerRef.current = null;
        sendActivity(ACTIVE_UNPREFER);
        setPreferUntil(0);
      }, 3600000);
    }
  }
  useEffect(() => {//report the activity of the user
    const onFocus = () => reportUsed(true);
    const onVisibility = () => {
      if (document.visibilityState === "visible") {
        reportUsed(true);
      } else {
        activityLastRef.current = 0;
        sendActivity(ACTIVE_HIDDEN);
      }
    };
    const onInput = () => reportUsed(false);
    const timer = setInterval(() => { if (document.hasFocus()) reportUsed(false); }, 60000);
    window.addEventListener('focus', onFocus);
    document.addEventListener('visibilitychange', onVisibility);
    document.addEventListener('pointerdown', onInput, true);
    document.addEventListener('keydown', onInput, true);
    return () => {
      clearInterval(timer);
      window.removeEventListener('focus', onFocus);
      document.removeEventListener('visibilitychange', onVisibility);
      document.removeEventListener('pointerdown', onInput, true);
      document.removeEventListener('keydown', onInput, true);
    };
  }, []);
  function cmdHost(host, cmd) {
    //Sending command to the host will change jobRef. So we create the entire
    //command string together for all the jobs, and send it in pieces below.
    const hosts = host === "" ? Object.keys(wssRef.current) : [host];
    const cmdstr = hosts.reduce((bcc, h) => ({
      ...bcc, [h]:
        jobRef.current.reduce((acc, v) => {
          if (v.Host === h) {
            if (cmd === "clear_all" && v.status >= 11) {
              return acc + `${v.PID}&REMOVE;`;
            } else if (cmd === "clear_selected" && v.status >= 11 && selectedRows.has(v.PID)) {
              return acc + `${v.PID}&REMOVE;`;
            } else if (cmd === "clear_finished" && v.status == 11) {
              return acc + `${v.PID}&REMOVE;`;
            } else if (cmd === "clear_skipped" && v.status == 11 && v.prog === "") {
              return acc + `${v.PID}&REMOVE;`;
            } else if (cmd === "clear_crashed" && v.status > 11) {
              return acc + `${v.PID}&REMOVE;`;
            } else if (cmd === "kill_all" && v.status < 11) {
              return acc + `${v.PID}&KILL;`;
            } else if (cmd === "kill_selected" && v.status < 11 && selectedRows.has(v.PID)) {
              return acc + `${v.PID}&KILL;`;
            } else if (cmd === "restart_selected" && v.status >10 && selectedRows.has(v.PID)) {
              return acc + `${v.PID}&RESTART;`;
            }
          }
          return acc;//do not concatenate
        }, "")
    }), {});
    Object.keys(cmdstr).forEach((host) => {
      const command = cmdstr[host];
      if (command && command.length > 0 && wssRef.current[host] && wssRef.current[host].readyState === WebSocket.OPEN) {
        if (cmd !== "kill_all" || window.confirm("Kill all jobs on " + (host === "" ? "all" : host) + "?")) {
          //Send at most about 1000 characters in each message, split at a command
          //boundary: older schedulers with libwebsockets handle 1024 bytes at a time.
          for (let start = 0; start < command.length;) {
            let end = command.length;
            if (end - start > 1000) {
              end = command.lastIndexOf(";", start + 1000) + 1;
              if (end <= start) end = command.indexOf(";", start) + 1 || command.length;
            }
            wssRef.current[host].send(command.substring(start, end));
            start = end;
          }
          console.log(now(), "Sending " + command + " to " + host);
        }
      }
    });
  }

  //The jobs shown in the table: running jobs of all hosts, or all jobs of the active host.
  const jobsShown = (jobs, act) => jobs.filter(
    row => (act.length === 0 && row.status < 10) || row.Host === act
  );
  const filteredJobs = jobsShown(job, active);
  //The text selected in the page, and clearing it (no optional chaining: Babel 6 of monitor.html does not know it)
  const textSelected = () => { const sel = window.getSelection(); return sel ? sel.toString() : ''; };
  const clearTextSelection = () => { const sel = window.getSelection(); if (sel) sel.removeAllRanges(); };
  useEffect(() => { selectedRowsRef.current = selectedRows; }, [selectedRows]);

  const handleMouseDown = (e, index) => {
    e.preventDefault();//no text selection while selecting rows
    clearTextSelection();//nor a text selection left from before (e.g., Ctrl+A)
    didDrag.current = false;
    setDragStart(index);
    setDragging(true);
  };

  const handleMouseEnter = (index) => {
    if (!dragging || dragStart === null) return;

    didDrag.current = true;

    const start = Math.min(dragStart, index);
    const end = Math.max(dragStart, index);

    setSelectedRows(
      new Set(filteredJobs.slice(start, end + 1).map(row => row.PID))
    );
  };

  const handleClick = (e, pid) => {
    // Don't process the click generated at the end of a drag
    if (didDrag.current) {
      didDrag.current = false;
      return;
    }

    const index = filteredJobs.findIndex(row => row.PID === pid);
    if (index < 0) return;
    const isModifier = e.ctrlKey || e.metaKey;
    if (e.shiftKey && shiftAnchor !== null) {
      const start = Math.min(shiftAnchor, index);
      const end = Math.max(shiftAnchor, index);
      const range = filteredJobs
        .slice(start, end + 1)
        .map(row => row.PID);
      setSelectedRows(prev => {
        if (isModifier) {
          // Ctrl+Shift: add the range to the existing selection
          const next = new Set(prev);
          range.forEach(pid => next.add(pid));
          return next;
        }
        // Shift alone: replace selection with the range
        return new Set(range);
      });
    } else if (isModifier) {
      // Ctrl/Cmd-click: toggle this row
      setSelectedRows(prev => {
        const next = new Set(prev);
        if (next.has(pid)) {
          next.delete(pid);
        } else {
          next.add(pid);
        }
        return next;
      });
      // Ctrl-click establishes a new anchor
      setShiftAnchor(index);
    } else {
      // Normal click: select only this row
      setSelectedRows(new Set([pid]));
      setShiftAnchor(index);
    }
  };
  const copySelectedRows = async () => {
    const selected = jobsShown(jobRef.current, activeRef.current).filter(job => selectedRowsRef.current.has(job.PID));

    const text = selected
      .map(job => Object.values(job).join("\t"))
      .join("\n");

    await navigator.clipboard.writeText(text);
  };
  useEffect(() => {
    //Whether keys go to a text field (where Ctrl+A and Ctrl+C keep their meaning)
    const isEditable = (el) => el && (el.isContentEditable || ['INPUT', 'TEXTAREA', 'SELECT'].includes(el.tagName));
    const handleKeyDown = (e) => {
      const jobTab = !activeRef.current.includes(':');//the job table is shown (not a drawing)
      if ((e.ctrlKey || e.metaKey) && !e.altKey && !e.shiftKey && jobTab && !isEditable(e.target)) {
        const key = e.key.toLowerCase();
        if (key === 'a') {//select all the jobs shown instead of the text of the page
          e.preventDefault();
          clearTextSelection();
          setSelectedRows(new Set(jobsShown(jobRef.current, activeRef.current).map(row => row.PID)));
          setShiftAnchor(null);
          return;
        } else if (key === 'c' && selectedRowsRef.current.size > 0 && !textSelected()) {
          e.preventDefault();//copy the selected jobs, unless some text is selected
          copySelectedRows();
          return;
        }
      }
      if (e.key === 'Escape') {
        clearTextSelection();
        setSelectedRows(new Set());
        setExpandedCell(null);
        setDragging(false);
        setDragStart(null);
        didDrag.current = false;
        setMenu(null);
      }
    };

    const handleClickOutside = (e) => {
      if (tableRef.current && !tableRef.current.contains(e.target)) {
        setSelectedRows(new Set());
      }
      if (popupRef.current && !popupRef.current.contains(e.target)) {
        setExpandedCell(null);
      }
      if (menuRef.current && !menuRef.current.contains(e.target)){
        setMenu(null);
      }
    };
    document.addEventListener('keydown', handleKeyDown);
    document.addEventListener('mousedown', handleClickOutside);
    return () => {
      document.removeEventListener('keydown', handleKeyDown);
      document.removeEventListener('mousedown', handleClickOutside);
    };
  }, []);
  //Ask for a host name and add it as a tab, which connects to it
  const connectHostPrompt = () => {
    const name = window.prompt("Host name (host or host:port)", "");
    const host = name ? name.trim() : "";
    if (host.length) {
      setHosts((oldVal) => ({...oldVal, [split_hostname(host)]: host}));
    }
  };
  const columns = ["Time", "Host", "PID", "Arguments","▹", "Low", "High", "Step", " ", "Progress"];
  try{
    return (
      <div ref={tableRef}>
        <ul className="inline tab_hosts" style={{zIndex: 10, position: "sticky", top: 0}}>
          <Menu title="Click to show the menu" label={(<span><img src="icon-monitor.png" alt="icon"></img><span>Menu</span></span>)} child={
            <ul className="menu-list" >
              <li onClick={() => { cmdHost(active, "clear_all"); }}>🧹 Clear All Jobs on {active === "" || wss[active] === undefined ? "all" : active}</li>
              {selectedRows.size>0 && <li onClick={() => { cmdHost(active, "clear_selected"); }}>☑️ Clear Selected Jobs on {active === "" || wss[active] === undefined ? "all" : active}</li>}
              <li onClick={() => { cmdHost(active, "clear_finished"); }}>✅ Clear Finished Jobs on {active === "" || wss[active] === undefined ? "all" : active}</li>
              <li onClick={() => { cmdHost(active, "clear_skipped"); }}>⏩ Clear Skipped Jobs on {active === "" || wss[active] === undefined ? "all" : active}</li>
              <li onClick={() => { cmdHost(active, "clear_crashed"); }}>❌ Clear Crashed Jobs on {active === "" || wss[active] === undefined ? "all" : active}</li>
              <li onClick={() => { cmdHost(active, selectedRows.size>0?"kill_selected":"kill_all"); }}>🛑 Kill {selectedRows.size>0?"Selected":"All"} Jobs on {active === "" || wss[active] === undefined ? "all" : active}</li>
              {selectedRows.size>0 && <li onClick={() => { cmdHost(active, "restart_selected"); }}>🔄 Restart Selected Jobs on {active === "" || wss[active] === undefined ? "all" : active}</li>}
              <li title="Connect to the scheduler of another host" onClick={connectHostPrompt}>🔗 Connect to Host…</li>
              <li title="Plots requested by maos are opened in this monitor for one hour, instead of the monitor used last, on all connected hosts" onClick={togglePrefer}>📌 {preferUntil > Date.now() ? `Stop Sending Plots Here (until ${new Date(preferUntil).toLocaleTimeString([], {hour: '2-digit', minute: '2-digit'})})` : "Send Plots Here for One Hour"}</li>
              {job.filter((row) => (row.status == 1 || row.status == 3)).map((row) =>
                (<li key={row.Host + row.PID} onClick={() => { cmdHostPid(row.Host, row.PID, "DRAW") }}>📊 Plot {row.PID} at {row.Host}</li>))}
            </ul>
          }></Menu>
          <li className={active === "" ? "active" : ""} onClick={() => setActive("")}>
            <span title="Active jobs">▶️ Active</span>
          </li>
          {Object.keys(hosts).filter((v) => hosts[v] != undefined).map((host) => (//List of hosts
            <li key={host} className={active === host ? "active" : ""}>
              <span title="Connect to host" onClick={() => { setActive(host); if (!wss[host]) connect(host); }}>{wss[host] ? "🟢" : "🔴"}</span>
              <span title="Switch to host" onClick={() => { setActive(host); }}>{host}</span>
              <span className="cross" title="Remove Host" onClick={() => { setActive(""); removeHost(host); }}>✖</span>
            </li>
          ))}
          {Object.keys(drawInfo).filter((job) => (drawInfo[job])).map((job) => (
            <li key={job} className={active === job ? "active" : ""}>
              <span onClick={() => { setActive(job) }}>📊{drawInfo[job].jobname}&nbsp; </span>
              <span className="cross" onClick={() => { setDrawInfo((oldInfo) => ({ ...oldInfo, [job]: undefined })); setActive(""); }}>✖</span>
            </li>))}
        </ul>
        {!active.includes(':') && (
          <table className="monitor">
            <colgroup>
            {columns.map((cl) => <col key={cl} title={cl} style={{width:widths[cl]}}></col>)}
            </colgroup>
            <thead>
              <tr>{columns.map((col) => col in widths?<ResizableColumn
              width={widths[col]} name={col} key={col}
              onWidthChange={(w) =>
                setWidths({ ...widths, [col]: w })
              }/>:<th key={col}>{col}</th>)}
              </tr>
            </thead>
            <tbody style={{ userSelect: dragging ? 'none' : 'auto' }} onMouseUp={() => setDragging(false)}>
              {filteredJobs.map((row, i) => (
                <tr key={row.PID} 
                    onClick={e => handleClick(e, row.PID)}
                    onMouseDown={(e) => {handleMouseDown(e, i);}}
                    onMouseEnter={() => {if (dragging) {handleMouseEnter(i)};}}
                    onContextMenu={(e)=>{e.preventDefault(); if(!selectedRows.has(row.PID)) setSelectedRows(new Set([row.PID]));setMenu({x: e.clientX, y: e.clientY, row})}}
                  style={{backgroundColor: selectedRows.has(row.PID) ? "#dbeafe" : undefined}}>
                  {columns.slice(0, 3).map((col) => <td key={col}>{row[col]}</td>)}
                  {columns.slice(3, 4).map((col) => <td key={col} title={row[col]}
                    className='show-overflow' style={{borderRight: 'none', borderBottom: 'none', display: 'flex'}}>
                    <span className='hide-overflow' style={{flex: 1}}>
                      <span >{row["Start Dir"]} </span>
                      <span style={{color:'#3584E4'}}>{row["Out Dir"]} </span>
                      {row[col]}
                    </span>
                    {expandedCell === row.PID && (
                      <div ref={popupRef} className='popup'
                        onMouseDown={(e) => e.stopPropagation()}>
                      {splitText(row[col]).map((word, i) => (<div key={i}>{word}</div>))}
                      </div>
                    )}</td>)}
                  <td key='expand' style={{textAlign: "center", borderLeft: 'none'}} 
                    onClick={(e)=>{setExpandedCell(expandedCell==row.PID?null:row.PID); e.stopPropagation()}}>▹</td>
                  {columns.slice(5,-2).map((col) => <td key={col}>{row[col]}</td>)}
                  <td className="jobIcon" key="icon" onClick={() => { cmdHostPid(row.Host, row.PID, row.status > 10 ? "REMOVE" : "KILL_ASK") }}>{row.icon}</td>
                  <Progress key="progress" text={row.prog} frac={row.frac}></Progress>
                </tr>
              ))}
            </tbody>
          </table>
        )}
        {menu && selectedRows.size>0 && (
            <ul ref={menuRef} className="menu-list" style={{
              position: "fixed",
              left: menu.x,
              top: menu.y,
              zIndex:1000,
            }}>
            <li onClick={() => {cmdHost(active, "clear_selected"); setMenu(null); }}><span  className="menu-icon">☑️</span>Clear Selected Jobs</li>
            <li onClick={() => {copySelectedRows(); setMenu(null);}}><span className="menu-icon">📑</span>Copy Selected Jobs</li>
            <li onClick={() => {cmdHost(active, "kill_selected"); setMenu(null);}}><span  className="menu-icon">🛑</span>Kill Selected Jobs </li>
            <li onClick={() => {cmdHost(active, "restart_selected"); setMenu(null);}}><span  className="menu-icon">🔄</span>Restart Selected Jobs</li>
            {job.filter((row) => (row.status == 1 || row.status == 3)).map((row) =>
              (<li key={row.Host + row.PID} onClick={() => { cmdHostPid(row.Host, row.PID, "DRAW");setMenu(null); }}>📊 Plot {row.PID} at {row.Host}</li>))}
        </ul>)}
        <DrawDaemon drawInfo={drawInfo} jobActive={active} drawOpenRef={drawOpenRef} removeDraw={removeDraw}
        updateDrawInfo={(info)=>{//update the tab label. Do not change the active tab: it is set when the tab is opened (requestDraw).
          setDrawInfo((oldInfo) => (!oldInfo[info[0]] || oldInfo[info[0]].jobname === info[1]) ? oldInfo : ({ ...oldInfo, [info[0]]: {...oldInfo[info[0]], jobname: info[1]}}))}}></DrawDaemon>
      </div>
    );
  }catch(err){
    console.log(Now(), "Failed to create jsx:", {wss, job, drawInfo} )
  }
}

ReactDOM.createRoot(document.getElementById("root")).render(<App />);
