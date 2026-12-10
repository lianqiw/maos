\page page94_scheduler Scheduler Protocol

This page describes how \c maos, \c monitor, \c drawdaemon, the browser, and
\c scripts/maos_client.py talk to the \c scheduler. See \ref compile-browser
and \ref compile-monitor for how to use them. The command values are defined
in \c sys/scheduler_client.h. Existing values must not be changed, because
\c maos and \c monitor of different versions connect to the same scheduler.

\section sched-files Source Files

- \c tools/scheduler.c &ndash; \c main(), the command handlers
  (\c respond_* listed in \c respond_list), and the monitor list.
- \c tools/scheduler_job.c &ndash; the list of queued, running, and
  finished jobs and the CPU/GPU accounting. It is tested by
  \c test/cmocka_scheduler.c.
- \c tools/scheduler_http.c &ndash; the built-in HTTP(S) and websocket
  server on the scheduler port.
- \c tools/scheduler_lws.c &ndash; the same with libwebsockets on port + 100,
  with the same authentication (http_auth_expected()).
- \c tools/scheduler_proxy.c &ndash; commands from the browser and the
  forwarding of \c maos data to it.
- \c sys/scheduler_client.c &ndash; the client side used by \c maos,
  \c monitor, and \c drawdaemon.

All sockets are served by one thread with \c poll() in \c listen_port()
(\c sys/sock.c). A handler must therefore not block, so that a slow or stalled
peer does not stop the scheduler:

- Browser connections (both servers) are non-blocking. Requests, websocket
  frames, and the TLS handshake are handled as data arrives, and messages to a
  browser are queued and sent as it accepts them. For a browser that is slow,
  the oldest large drawing messages are dropped beyond 32 MB pending, and it is
  disconnected when other messages (e.g., job status) exceed 64 MB (or 10000
  messages with libwebsockets). A monitor reconnects and receives the full
  status.
- Drawing data from \c maos (\c ws_proxy_read() in \c scheduler_proxy.c) is
  read as it arrives and forwarded once a message is complete, so a \c maos
  that stops in the middle of a message (e.g., in a debugger) does not block.
- Messages to the GTK monitors (TCP or unix socket) are queued per monitor and
  sent as the socket accepts them (\c monitor_write()), so a slow monitor does
  not stall the scheduler; a monitor with more than 16 MB pending is
  disconnected and receives the full status when it reconnects. Replies to
  \c maos are still written with a timeout.

When \c maos asks for a new drawing connection (\c CMD_DRAWCLI), the request
is queued and sent to the monitor that the user is using
(\c monitor_request_draw()):

1. The monitor where the user chose "Send plots here" (\c ACTIVE_PREFER)
   within the last hour. Choosing it in another monitor replaces it.
2. Otherwise the monitor used most recently (\c ACTIVE_USED: focused, or
   input) within the last 10 minutes and not hidden (\c ACTIVE_HIDDEN).
3. Otherwise, or if the chosen monitor does not answer within 3 seconds, all
   browser monitors with plotting enabled (or else one GTK monitor). Hidden
   monitors are asked only if no monitor that is not hidden can be, so that
   a background tab does not take the plots. A browser monitor reports that
   it is hidden also when it connects.

The monitors report the activity with \c CMD_ACTIVE (GTK) or \c ACTIVE
(browser). The first browser that answers with \c DRAW is used; the
connections of the others are closed. When the drawing link to \c maos ends,
or cannot be set up, the browser connection is closed too. When the browser
connection drops without a websocket close (e.g., the browser loses the
network), the scheduler keeps the drawing link for 60 seconds, so that \c maos
keeps drawing, and queues what \c maos sends (dropping the oldest large
messages beyond 32 MB). A browser that asks \c DRAW for the pid of that
\c maos (from its \c DRAW_PID message) within this time takes the link over
and receives the queue; the browser does so 0.5, 3, 6, ... seconds after the
drop.

When \c maos exits, \c draw() saves its drawing connections in the scheduler,
and the next \c maos reuses one instead of asking for a new one, so plots stay
in the same window or tab. While a monitor is in use (1 or 2 above), only a
connection that it opened (as the chosen monitor, not after asking all of
them) is reused. Otherwise a new one is requested from it, so plots do not
keep going to another monitor. The scheduler recognizes the saved copy of a
connection by its socket inode.

\section sched-conn Connections

The scheduler listens on a unix socket \c $TEMP/scheduler and on TCP port
\c PORT (\c ~/.aos/port, or computed from the user name). \c maos on the same
host uses the unix socket. Connections from other hosts, \c monitor and
\c drawdaemon connecting by host name, and \c maos_client.py use TCP.

Only one scheduler runs for a socket and port. The lock file \c
$TEMP/scheduler.pid allows one per \c $TEMP; it is replaced by a scheduler of a
newer \c scheduler_version. In addition, a scheduler exits at startup if
another process accepts connections on the unix socket or holds \c PORT or
\c PORT+100 (libwebsockets), e.g., a scheduler started with another \c HOME
but the same port. \c maos that cannot connect launches the scheduler, which
exits if one is already running.

A separate scheduler instance, e.g., for the jobs of a test build, is selected
by \c MAOS_SCHEDULER_SOCKET (an absolute path): \c maos and \c skyc connect to
that unix socket instead of \c $TEMP/scheduler, and the scheduler they launch
inherits the variable and serves it, with the lock file at the same path with
\c .pid appended. Such a scheduler opens no TCP port (so there is no browser
monitor, and it does not conflict with the default scheduler) unless
\c MAOS_SCHEDULER_PORT is also set, which replaces \c PORT.

The unix socket is protected by file permissions and is not authenticated.
A TCP connection must first authenticate with \c CMD_AUTH; any other command
on an unauthenticated TCP connection closes it without a reply.

\c CMD_AUTH is a challenge-response: the scheduler sends a random nonce
string, the client replies with the string \c base64(sha1(nonce+password)),
and the scheduler replies with int 0 (authenticated for the lifetime of the
connection) or -1 (and closes). The password is the first line of
\c ~/.aos/htpasswd. It protects against replaying a recorded answer, but the
traffic is not encrypted and a man in the middle can take over an
authenticated connection. Use the TCP port only on a trusted network, or
tunnel it over SSH.

\section sched-format Message Format

All integers are native (little endian on supported platforms) 32-bit
\c int. A string is sent as an int length, including the terminating NUL,
followed by the bytes (\c stwritestr() and \c streadstr(); strings longer than
1 MiB are rejected). A file descriptor is passed with \c SCM_RIGHTS
(\c stwritefd()) and works over the unix socket only.

Every request starts with \c int[2] = {command, arg}. The meaning of \c arg
depends on the command; for commands sent by \c maos about its own job it is
the pid of \c maos and must be positive. The table lists the payload that
follows the header and the reply. Commands without a reply get none.

| Command | Value | Sent by | arg | Payload | Reply |
|---|---|---|---|---|---|
| CMD_START   | 1  | maos | pid | int nthread, int flag: bit 0 to wait for the scheduler, bits 1 and up the number of GPUs (all if not given). Sent again without bit 0 after the GPUs are initialized, with the number used, which replaces the count (scheduler_update_resource()). A GPU job counts as max(GPUs, 2) CPUs | int S_START when it may start, if waiting |
| CMD_FINISH  | 2  | maos | pid | | |
| CMD_STATUS  | 3  | maos | pid | status_t | |
| CMD_CRASH   | 4  | maos | pid | | |
| CMD_MONITOR | 5  | monitor | option: INT_MIN with bit 0 for load, bit 1 for plotting, bit 2 for text | | the job list, then updates (see below) |
| CMD_PATH    | 6  | maos | pid | string: command line with \c \\n between arguments | |
| CMD_KILL    | 7  | monitor | job pid | | |
| CMD_TRACE   | 8  | maos | pid | string: \c addr2line command | string |
| CMD_PROBE   | 9  | monitor | 0 | | int[3] {MON_VERSION, 0, 0} |
| CMD_DRAWCLI | 10 | draw() | >0: save the fd with this id; -10000..-1: get the fd saved with id -arg; otherwise request a new drawdaemon for job arg+10000 | fd if saving | int 0 and fd, or int -1 |
| CMD_REMOVE  | 11 | monitor | job pid, or -1 for all | | |
| CMD_DRAWSER | 12 | drawdaemon, monitor | >0: job pid; <=0: -id of a pending draw() request | | int 0 or -1 |
| CMD_MAOSCLI | 13 | maos_client.py | job pid | | int 0 or -1, then the connection is passed to maos |
| CMD_MAOSSER | 14 | maos | pid | | (keeps the connection to send MAOS_* commands) |
| CMD_RESTART | 15 | monitor | job pid | | |
| CMD_KILLED  | 16 | maos | pid | | |
| CMD_DUMMY   | 17 | (unused) | 0 | | |
| CMD_LAUNCH  | 18 | maos -d, skyc -d | number of strings: 2 for exe and command line, 1 for the command line only | strings | int 0 or -1 |
| CMD_AUTH    | 19 | TCP clients | 0 | see above | |
| CMD_ACTIVE  | 20 | monitor | ACTIVE_HIDDEN (0), ACTIVE_USED (1), ACTIVE_PREFER (2), or ACTIVE_UNPREFER (3) | | |

CMD_ACTIVE is new in \c scheduler_version 55. An older scheduler closes the
connection for an unknown command, so the GTK monitor sends it only after
receiving MON_VERSION 55 or later.

CMD_DRAWCLI passes descriptors and is only accepted over the unix socket.
CMD_DRAWSER and CMD_MAOSCLI hand the connection to another process and
remove it from the scheduler.

\section sched-monitor Messages to Monitors

The GTK monitor receives \c int[3] = {MON_*, pidnew, pid} messages, with
\c pidnew different from \c pid when a queued job is launched or restarted:

- \c MON_STATUS (3) followed by \c status_t.
- \c MON_PATH (6) followed by the job path as a string.
- \c MON_LOAD (14) with the third int holding the memory usage percentage in
  the lower 16 bits and the CPU usage percentage in the upper bits.
- \c MON_DRAWDAEMON (2) with the job pid asks the monitor to start a
  drawdaemon.
- \c MON_VERSION (13) answers CMD_PROBE. It is also sent when the monitor
  connects, with \c scheduler_version as the second int (55 or later).

The browser (websocket protocol \c maos-monitor-protocol) receives text
messages instead, each terminated by \c $ and with fields separated by \c &:
- \c pid&PATH&path$
- \c pid&STATUS&pidnew&info&start time&errhi&errlo&iseed&nseed&isim&nsim&rest&total&step time$
- \c pid&DRAW$ to open a plot.

Each command it sends is \c pid&NAME followed by \c ; (or a newline), where
NAME is \c REMOVE, \c KILL, \c RESTART, \c DRAW, \c DRAW_FIGFN, \c DRAW_PAUSE, \c DRAW_RESUME, or
\c DRAW_SINGLE (see \c ws_proxy_command()). \c ACTIVE reports the activity of
the user, with the \c ACTIVE_* value in place of pid. Plot data from \c maos is
forwarded to the browser as binary messages through the
\c maos-drawdaemon-protocol connection.

\section sched-test Testing

\c make \c check-scheduler in the \c test folder of the build directory
starts a scheduler on a temporary home folder and port and runs the Python
scripts in \c test/scheduler, which check the commands above over both
sockets, authentication, invalid input, and the websocket interfaces. It is
not part of \c make \c check because it starts processes and uses the
network.
