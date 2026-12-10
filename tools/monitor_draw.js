"use strict"; //every variable need to be defined
//Low pass filter an image in place: newData.data=newData.data*lpf+oldData.data*(1-lpf) if both have images of the
//same size and lpf is not 1. Points are not filtered.
function lpfDrawdata(newData, oldData, lpf){
  try{
    if('data' in oldData && 'data' in newData && lpf!=1){
      const ny=newData['data'].length;
      if(ny>0 && ny==oldData['data'].length){
        const nx=newData['data'][0].length;
        if(nx==oldData['data'][0].length){
          for (let iy = 0; iy < ny; iy++) {
            for (let ix=0; ix<nx; ix++){
              newData['data'][iy][ix]=newData['data'][iy][ix]*lpf+oldData['data'][iy][ix]*(1.-lpf);
            }
          }
        }
      }
    }/*else if('pts' in oldData && 'pts' in newData){
      const nx=newData['pts'].length;
      if(nx==oldData['pts'].length){
        for (let ix=0; ix<nx; ix++){
          newData['pts'][ix]=newData['pts'][ix]*lpf+oldData['pts'][ix]*(1-lpf);
        }
      }
    }*/
  }catch(err){
    console.log(now(), err);
  }
}
const DRAW_RECONNECT_MAX = 5;//attempts to reconnect a drawing tab whose connection dropped, after 0.5, 3, 6, ... seconds
//(within the 60 seconds that the scheduler keeps the link to maos for it)
const DrawDaemon = React.memo(({ drawInfo, jobActive, updateDrawInfo, drawOpenRef, removeDraw}) => {
  //Notice that the state variables do CHANGE at every re-rendering. It just does not change within a rendering
  const { useState, useEffect, useRef } = React;
  const [topActive, setTopActive] = useState({});//active fig
  const [botActive, setBotActive] = useState({});//active name
  const [figSeq, setFigSeq] = useState(0);//figure sequence number (index of drawData). triggers plotly update.
  const [cumStart, setCumStart]=useState(0);//time step to start cumulative plot.
  const [cumInput, setCumInput]=useState(0);//capture input value without changing cumStart instantenously
  const [lpfInput, setLpfInput]=useState(1);//low pass filter to slow down update
  const [climTauInput, setClimTauInput]=useState(3)//time (s) of the recent data range used for the color limits
  const lpf=useRef(1); //use reference avoid closure capture stale data
  const [figName, setFigName]=useState('');
  const [cumPlot, setCumPlot]=useState(false);//plot cumulative plot
  const [xRange, setXRange]=useState(0);//x axis range. Only applicable when the x axis lable contains Step
  const [hide, setHide]=useState(()=>{//parts hidden in all plots, kept in the browser
    try{ return JSON.parse(localStorage.getItem('maos_plot_hide'))||{}; }catch(e){ return {}; }
  });
  const toggleHide=(key)=>setHide(old=>{
    const val={...old, [key]: !old[key]};
    try{ localStorage.setItem('maos_plot_hide', JSON.stringify(val)); }catch(e){}
    return val;
  });
  const [wss, setWss]=useState({});
  const [pause, setPause]=useState({});
  //Use useRef for data that is not directly related to rendering.
  const jobRef = useRef({});//job data. 
  const wssRef = useRef({});//mutable ref object that persists for the entire lifecycle of the component.
  const reconnectRef = useRef({});//number of reconnection attempts of each job since its last plot
  const chartRef = useRef(null);//for plotly. References a DOM object.
  const layout=useRef({});//remember the current layout
  const drawnLayout=useRef(null);//layout of the plot in the chart
  const gif=useRef(null)
  const gifActive=useRef(0)
  const chartSize=useRef({})
  const figSeqFrame=useRef(0)//pending animation frame of bumpFigSeq()
  //Redraw at most once per animation frame: plot data may arrive faster than a
  //slow plot (many images or traces) is drawn, and one update per message then
  //queues more updates than React allows (Maximum update depth exceeded).
  function bumpFigSeq(){
    if(figSeqFrame.current) return;
    figSeqFrame.current=requestAnimationFrame(()=>{
      figSeqFrame.current=0;
      setFigSeq(old => old + 1);
    });
  }
  useEffect(() => () => {//cancel a pending redraw upon unmount
    if(figSeqFrame.current) cancelAnimationFrame(figSeqFrame.current);
  }, []);
  //Do not use state variables in function. Stale value will be captured
  //When update state vars, must use callback style to avoid stale reference
  //Connect the drawing tab job. pidReconnect: the maos pid to ask again when the connection of the tab
  //dropped, keeping its plots. Otherwise the pid in job is asked and the tab starts empty.
  function connect(hostname, job, pidReconnect) {
    if (!hostname || hostname.length == 0) {
      drawOpenRef.current[job] = false;//no connection for this job
      return false;
    }
    const hostname0 = hostname;
    const [host, pidJob] = job.split('#')[0].split(':', 2);//job is host:pid, or host:pid#n for another connection with the same pid
    const pid = pidReconnect || pidJob;
    if (hostname.indexOf(':') == -1) {
      hostname += port;
    }
    let ws;
    if (!wssRef.current[job]) {
      //console.log(now(),`Drawdaemon is connecting for ${job} at ${pcol}${hostname}`);
      try {
        ws = new WebSocket(ws_url(hostname), "maos-drawdaemon-protocol");
      } catch (error) {
        console.log(now(), `Unable to create websocket for ${host} error is ${error}`);
        drawOpenRef.current[job] = false;
        return false;
      }
      wssRef.current[job] = ws;//register now so that a second request before onopen does not open another connection
    } else {
      console.log(now(),`Drawdaemon is already active for ${host} ${pid}`);
      return true;//already setup
    }
    ws.onopen = () => {
      console.log(now(),`Drawdaemon connecting for ${job}`);
      ws.binaryType = 'arraybuffer';
      setWss((oldVal) => ({ ...oldVal, [job]: true }));
      if (!pidReconnect) {
        setBotActive((oldVal) => ({ ...oldVal, [job]: {} }))//Initialize botActive to empty object to avoid undefined error
        setTopActive((oldVal) => ({ ...oldVal, [job]: {} }))//initialize to empty
        jobRef.current[job] = { 'drawData': {}, 'layout':{}};//empty plots
      }
      console.log(now(),`Drawdaemon connected for ${job}` + (pidReconnect ? ` (reconnected to ${pid})` : ''));
      ws.send(pid + "&" + "DRAW" + ";");
    };

    ws.onclose = (event) => {//we keep plots when connection is closed.
      if (wssRef.current[job] === ws) {//not replaced by a newer connection
        setWss((oldVal) => ({ ...oldVal, [job]: false }));
        delete wssRef.current[job];
        drawOpenRef.current[job] = false;//a new drawing request may reuse this job
        const pidRun = jobRef.current[job] && jobRef.current[job]['pid'];
        if (pidRun === undefined) {//no plot arrived: the request went elsewhere or failed
          delete jobRef.current[job];
          removeDraw(job);
        } else if (event.code === 1006 && pidRun > 0) {//dropped (e.g., by the network) while maos is running: ask it again
          const n = (reconnectRef.current[job] || 0) + 1;
          if (n <= DRAW_RECONNECT_MAX) {
            reconnectRef.current[job] = n;
            const delay = n == 1 ? 500 : 3000 * (n - 1);
            console.log(now(), `Drawdaemon reconnects to ${job} in ${delay / 1000} seconds`);
            setTimeout(() => {//unless the tab is closed, reconnected, or used by a new request meanwhile
              if (!wssRef.current[job] && jobRef.current[job] && jobRef.current[job]['pid'] === pidRun) {
                drawOpenRef.current[job] = true;
                connect(hostname0, job, pidRun);
              }
            }, delay);
          }
        }
      }
      console.log(now(), `Drawdaemon disconnected from ${job} (code ${event.code}${event.reason ? ' ' + event.reason : ''}, ${event.wasClean ? 'clean' : 'not clean'})`);
    };
    ws.onerror = (err) => {
      console.error(now(), hostname, "Drawdaemon connection error", err);
    };
    ws.onmessage = (event) => {
      if (typeof event.data === "string") {//instanceof does not work for string
        console.log(now(), `Got unexpected text data ${event.data}`);
      } else if (event.data instanceof Blob) {//Blob is read only
        console.log(now(),"Got unexpected blob data with bytes ", event.data.size);
      } else if (event.data instanceof ArrayBuffer) {//ArrayBuffer support writing.
        let drawData = procBuffer(event.data); //separate into function for testing
        reconnectRef.current[job] = 0;
        //The plotting session of this connection, incremented when a session (maos) ends. Per connection, as one
        //ending would otherwise remove the plots of another that were updated before.
        if (jobRef.current[job]['session'] === undefined) jobRef.current[job]['session'] = 1;
        drawData.session = jobRef.current[job]['session'];
        if ('pid' in drawData) {
          const pidOld = jobRef.current[job]['pid'];
          if (pidOld !== undefined && pidOld !== drawData['pid']) {//a new session (maos) reusing this connection
            jobRef.current[job]['active'] = undefined //reset active page
            //Plots not yet updated by the new session. Each restarts its layout (axis ranges, zoom, color limits) with its first plot.
            jobRef.current[job]['fresh'] = {};
          }
          jobRef.current[job]['pid'] = drawData['pid'];
          const jobname = host + ':' + drawData['pid'];
          if (jobRef.current[job]['jobname'] !== jobname) {//only when it changes: drawInfo here is captured when connecting
            jobRef.current[job]['jobname'] = jobname;
            updateDrawInfo([job, jobname]);
          }
        }
        if ('path' in drawData) {
          jobRef.current[job]['path'] = drawData['path'];
        }
        if ('exename' in drawData) {
          jobRef.current[job]['exename'] = drawData['exename']
        }
        if ('final' in drawData) {
          jobRef.current[job]['pid'] = -1;//pid is no longer active
          const session=drawData['session']
          //Remove drawData with session less than this session
          jobRef.current[job]['drawData']=Object.fromEntries(
            Object.entries(jobRef.current[job]['drawData']).map(([key, item])=>
            [key, Object.fromEntries(//filter each fn
                Object.entries(item).filter(([key2, item2])=>
                  item2 && item2.session==session))
            ]).filter(([key, item])=>Object.keys(item).length>0)
          )
          jobRef.current[job]['session'] += 1;
          finishGif()
        }
        const fig = drawData['fig'];
        const name = drawData['name'];
        if (fig && name) {
          try {
            if (!jobRef.current[job]['active']) {
              jobRef.current[job]['active'] = fig;
              //Initialize topActive to first figure 
              setTopActive((oldVal) => ({ ...oldVal, [job]: fig }))
            }
            if (!jobRef.current[job]['drawData'][fig]) {
              jobRef.current[job]['drawData'][fig] = {}
              //Initialize botActive to first figure of the group
              setBotActive((oldVal) => ({ ...oldVal, [job]: { ...oldVal[job], [fig]: name } }))
            }
            const fresh = jobRef.current[job]['fresh'];
            let restart = false;//first plot of fig/name in a new session
            if (fresh && !(fresh[fig] && fresh[fig][name])) {
              fresh[fig] = { ...fresh[fig], [name]: true };
              restart = true;
              if (jobRef.current[job]['layout'][fig]) {
                delete jobRef.current[job]['layout'][fig][name];//created again below
              }
            }
            if (!restart && lpf.current<1 && lpf.current>0 && name in jobRef.current[job]['drawData'][fig]){
              lpfDrawdata(drawData, jobRef.current[job]['drawData'][fig][name], lpf.current);
            }
            jobRef.current[job]['drawData'][fig][name] = drawData;
            if(!jobRef.current[job]['layout'][fig]){
              jobRef.current[job]['layout'][fig]={};
            }
            if(!jobRef.current[job]['layout'][fig][name]){
              jobRef.current[job]['layout'][fig][name]={autosize: true, margin: {t:40, b:40, l:50, r:90, autoexpand:true}, 
                uirevision: Math.random(), title:{}, xaxis:{autorange: true, range:[-1,1]}, yaxis:{autorange: true, range:[-1,1]}}
            }
          } catch (err) {
            console.log(now(),{ err, drawData, jobRef, job });
          }
        }
        bumpFigSeq();
      } else {
        console.error(now(), "Invalid data:", event.data);
      }
    };

    return true;
  }//function connect
  //Persist chart user initiated zoom. Plotly.purge() removes the event handlers
  //of the chart, so they are attached again after each draw if missing.
  const handleRelayout = (event) => {
    if (!layout.current) return;
    if (event['xaxis.range[0]'] !== undefined &&
        event['xaxis.range[1]'] !== undefined) {
      layout.current.xaxis.range = [
          event['xaxis.range[0]'],
          event['xaxis.range[1]']
      ];
    }
    if (event['yaxis.range[0]'] !== undefined &&
        event['yaxis.range[1]'] !== undefined) {
      layout.current.yaxis.range = [
          event['yaxis.range[0]'],
          event['yaxis.range[1]']
      ];
    }
  };
  function attachHandlers(chart) {
    if (!chart || !chart.on || chart._maosRelayout === handleRelayout) return;
    if (chart._maosRelayout) chart.removeListener('plotly_relayout', chart._maosRelayout);
    chart.on('plotly_relayout', handleRelayout);
    chart._maosRelayout = handleRelayout;
  }
  function purgeChart() {//purge removes the handlers too
    if (!chartRef.current) return;
    Plotly.purge(chartRef.current, 0);
    chartRef.current._maosRelayout = undefined;
    drawnLayout.current = null;
  }
  useEffect(() => {//run ones upon mount and state change
    Object.keys(drawInfo).map((job) => {
      if (drawInfo[job]) {//host:port->hostname
        if (!wssRef.current[job] && drawOpenRef.current[job]) {//only a new request (requestDraw). A tab whose connection closed keeps its plots.
          connect(drawInfo[job].hostname, job);
        }
      } else { // close plot
        if (wssRef.current[job]) {//close page
          console.warn(`Close Drawdaemon connection to ${job}`)
          wssRef.current[job].close();//drop connection
        }
        jobRef.current[job] = { 'drawData': {} , 'layout': {}};//remove plots
        purgeChart();//delete plot
      }
    })
  }, [drawInfo]);
  function saveFile(format, filename){
    Plotly.downloadImage(chartRef.current, {
      format: format,
      width: chartRef.current.clientWidth,
      height: chartRef.current.clientHeight,
      scale: window.devicePixelRatio,
      filename: filename
    });
  }
  function startGif(filename){
    if(!chartRef.current) return;
    if(gifActive.current) finishGif()
    chartSize.current=chartRef.current.getBoundingClientRect();
    const {width, height}=chartSize.current
    if(width<=0 || height<=0) return
    //console.log(now(), 'Create new GIF instance')
    gifActive.current=1
    let g=new GIF({
      workers: 4, quality: 10, dither: false, repeat: 0,
      width: Math.round(width*window.devicePixelRatio),
      height: Math.round(height*window.devicePixelRatio),
      workerScript: 'gif.worker.js'//relative to the page, which may be in a sub folder
    })
    gif.current=g

    g.on('start', () => console.log(now(), `GIF started processing ${g.frames.length} frames for ${filename}.gif`));
    /*let lastStep=-1
    g.on('progress', (p) => {
      const step = Math.floor(p * 10);
      if (step > lastStep) {
          lastStep = step;
          console.log(now(), `GIF processed ${Math.min(step * 10, 100)}% of ${g.frames.length} frames for ${filename}.gif`);
      }
    });*/
    g.on('finished', blob =>{
      console.log(now(), `GIF finished processing ${g.frames.length} frames for ${filename}.gif`)
      const url=URL.createObjectURL(blob)
      const a=document.createElement('a')
      a.href=url
      a.download=filename+'.gif'
      a.click()
      setTimeout(()=>URL.revokeObjectURL(url), 1000)
    })
  }
  function finishGif(){
    if(gifActive.current){
      gif.current.render()
      gifActive.current=0
    }
  }
  function addCounter(layout) {
    const counter = {
        xref: 'paper',
        yref: 'paper',
        x: 1,
        y: 1,
        xanchor: 'right',
        yanchor: 'top',
        text: `${gif.current.frames.length}`,
        showarrow: false,
        font: { size: 15, color: '#000' },
    };

    layout.annotations = [
        ...(layout.annotations || []).filter(a => !a.name || a.name !== 'frameCounter'),
        { ...counter, name: 'frameCounter' }
    ];
  }

  function removeCounter(layout) {
    layout.annotations = (layout.annotations || [])
        .filter(a => a.name !== 'frameCounter');
  }
  useEffect(() => {//trigger plotting if page switched or data is updated
    if (chartRef.current && !pause[jobActive]) {
      try {
        let clear = 1;
        if (jobActive !== '' && jobRef.current[jobActive] && jobRef.current[jobActive]['drawData']
          && jobRef.current[jobActive]['drawData'][topActive[jobActive]]
          && botActive[jobActive][topActive[jobActive]]) {
          const drawData = (jobRef.current[jobActive]['drawData'][topActive[jobActive]][botActive[jobActive][topActive[jobActive]]]);
          layout.current = (jobRef.current[jobActive]['layout'][topActive[jobActive]][botActive[jobActive][topActive[jobActive]]]);
          if (drawData) {
            const id=(drawData.fig+'_'+drawData.name).replace(/[:\s]+/g, "_");
            setFigName(id);
            if(drawData.cumPlot!==cumPlot || drawData.cumStart!==cumStart){
              drawData.cumPlot=cumPlot;
              drawData.cumStart=cumStart;
              //Plotly.purge(chartRef.current, 0);
            }
            drawData.climTau=parseFloat(climTauInput)
            if(drawData.xlabel && drawData.xlabel.includes('Step') && xRange>0){
              const i=drawData.xlabel.indexOf('(')
              if(i>=0) drawData.xlabel=drawData.xlabel.slice(0, i)
              drawData.xlabel+='(normalized)'
              drawData.xRange=xRange
            }
            const traces  = makeTraces(drawData, layout.current, hide);
            if (traces.length) {
              if(gifActive.current){
                addCounter(layout.current)
              }else{
                removeCounter(layout.current)
              }
              if(drawnLayout.current !== layout.current){
                //Another plot: start from a new chart. Plotly.react() keeps state of the
                //previous plot, with which square pixels may stretch the axis range
                //instead of shrinking the plot area.
                purgeChart();
                drawnLayout.current = layout.current;
              }
              Plotly.react(chartRef.current, traces, layout.current, { responsive: true })//responsive: fills and follows the container
              .then(()=>{
                  attachHandlers(chartRef.current);
                  adjustSide(chartRef.current, layout.current);//next to the plot area
                  return gifActive.current?Plotly.toImage(chartRef.current, 
                    {format: 'png', 
                    width: chartSize.current.width, 
                    height: chartSize.current.height,
                    scale: window.devicePixelRatio}):null
                }).then((png)=>{
                  if(png){
                    const img=new Image()
                    img.src=png
                    img.decode().then(()=>{gif.current.addFrame(img, {delay: 100, copy:true})})
                  }
                })
              clear = 0;              
            }
          }
        }
        if (clear) {
          purgeChart();
        }
      } catch (err) {
        purgeChart();
        console.log(now(),err, { jobActive, jobRef, topActive, botActive });
      }
    }
    //Use ResizeObserver to handle container resize. After Plotly.Plots.resize(),
    //the plot is drawn again with Plotly.react(), which computes the plot area
    //that square pixels (constrain: 'domain') shrink from the full one: resize
    //alone keeps the one of the previous size, so a plot that is not updated
    //(e.g., the segment error) stays small after the window grows.
    let resizeFrame=0;
    const resizeObserver = new ResizeObserver(() => {
      if(resizeFrame) return;//once per animation frame while resizing
      resizeFrame=requestAnimationFrame(() => {
        resizeFrame=0;
        const chart=chartRef.current;
        if(!chart) return;
        Plotly.Plots.resize(chart).then(() => {//new size, then the plot area from the full one
          if(chart.data && chart.data.length && chart.layout){
            fullDomain(chart.layout);
            return Plotly.react(chart, chart.data, chart.layout, { responsive: true })
              .then(() => adjustSide(chart, layout.current));
          }
        }).catch((err) => console.log(now(), 'resize', err));
      });
    });
    resizeObserver.observe(chartRef.current);

    return () => {
      resizeObserver.disconnect();
      if(resizeFrame) cancelAnimationFrame(resizeFrame);
    };
  }, [figSeq, cumStart, cumPlot, pause, xRange, hide]);

  useEffect(() => {//switch page
    try {
      if (wssRef.current[jobActive] && wssRef.current[jobActive].readyState === WebSocket.OPEN
        && jobRef.current[jobActive] && jobRef.current[jobActive]['pid'] > -1
        && topActive[jobActive] && botActive[jobActive][topActive[jobActive]]) {
        wssRef.current[jobActive].send(`${jobRef.current[jobActive]['pid']}&DRAW_FIGFN&${topActive[jobActive]}&${botActive[jobActive][topActive[jobActive]]}`);//let server know the current jobActive page.
      }
      finishGif()
      setFigSeq(old => old + 1);//trigger plot update
    } catch (err) {
      console.log(now(),{ err, jobActive, wssRef, jobRef, topActive, botActive });
    }
  }, [jobActive, topActive, botActive]);

  try {
    return jobRef.current[jobActive] && jobRef.current[jobActive]['drawData'] && Object.keys(jobRef.current[jobActive]['drawData']).length ? (<div>
      <ul className="inline tab_hosts"> {/*draw top-notebook (horizontal)*/}
        {Object.keys(jobRef.current[jobActive]['drawData']).sort().map((fig) => (
          <li key={fig} className={topActive[jobActive] === fig ? "active" : ""}
            onClick={() => { setTopActive(oldVal => ({ ...oldVal, [jobActive]: fig })); setPause(oldVal=>({...oldVal, [jobActive]:false}));}}
          >{fig}</li>))}  
        <li title="Pause or Resume ploting" onClick={() => { setPause(oldVal=>({...oldVal, [jobActive]:oldVal[jobActive]?false:true}));}}>{pause[jobActive] ? "▶️" : "⏸️"}</li>
        <li title="Stop receiving more data for plotting" onClick={() => { if(wssRef.current[jobActive]) wssRef.current[jobActive].close() }}>{wss[jobActive]?"⏹️" : "🛑"}</li>
        <li title="Cumulative ploting" className={cumPlot?"active":""} onClick={()=>{if(!cumInput) {setCumInput(0.1); setCumStart(0.1);}setCumPlot(oldVal=>!oldVal)}}>🎢</li>
        <Menu label={(<span style={{padding:'0.3em'}}>Options</span>)} child={<ul className="menu-list" >
          <FloatInput title='Set x axis range' name='Set x axis range' value={xRange} min="0"
            onChange={setXRange} onApply={setXRange}/>
          <FloatInput title='Set cumulative plotting starting index' name='Set cumu start' value={cumInput} step="0.1" min="0" 
            onChange={setCumInput} onApply={(value)=>{setCumStart(value); setCumPlot(true);}}/>
          <FloatInput title="Set frame update low pass filter" name="Set frame update LPF" value={lpfInput} step="0.001" min="0" max="1"
            onChange={setLpfInput} onApply={(value)=>{lpf.current=value}}/>
          <FloatInput title="Time (s) over which the data range must stay smaller before the color limits narrow. They widen at once when the data exceed them." name="Set clim narrowing time (s)" value={climTauInput} step="0.5" min="0"
            onChange={setClimTauInput}/>
          {[['title', 'Title'], ['legend', 'Legend'], ['colorbar', 'Colorbar'], ['xlabel', 'X Axis Label'], ['ylabel', 'Y Axis Label']].map(([key, name])=>(
            <li key={key} title={'Show or hide the '+name.toLowerCase()+' in all plots'} onClick={()=>toggleHide(key)}>{hide[key]?'☐':'☑️'} {name}</li>))}
        </ul>}/>
        <Menu label={(<span style={{padding:'0.3em'}}>💾 Save</span>)} child={<ul className="menu-list" >
          {(gifActive.current)&&
           (<li onClick={()=>{finishGif()}}>💾 Stop Recording Animation</li>)||
           (<li onClick={()=>{startGif(figName)}}>🎞️ Record Animation as {figName}.gif</li>)
          }
          <li onClick={()=>{saveFile('png', figName);}}>🖼️ Save as {figName}.png</li>
          <li onClick={()=>{saveFile('jpeg', figName);}}>🏞️ Save as {figName}.jpg</li>
          <li onClick={()=>{saveFile('svg', figName);}}>📐 Save as {figName}.svg</li>
          <li onClick={()=>{saveFile('webp', figName);}}>🅿️ Save as {figName}.webp</li>
        </ul>}/>
      </ul>
      <div className="layout">
        <ul className="tab_hosts" style={{width:'8em', overflowY: 'auto'}}>{/*draw sub-notebook (vertical)*/}
          {jobRef.current[jobActive]['drawData'][topActive[jobActive]] &&
            Object.keys(jobRef.current[jobActive]['drawData'][topActive[jobActive]]).sort().map((name) => (
              <li key={name} className={botActive[jobActive][topActive[jobActive]] === name ? "active" : ""}
                onClick={() => { setBotActive(oldVal => ({ ...oldVal, [jobActive]: { ...oldVal[jobActive], [topActive[jobActive]]: name } })); }}
              >{name}</li>))}
        </ul>
        <div id="chart" ref={chartRef}></div></div>
    </div>) : (<div id="chart" ref={chartRef}></div>)
  } catch (err) {
    console.log(now(),{ err, jobRef, topActive, botActive, jobActive });
  }
})

window.DrawDaemon = DrawDaemon;
