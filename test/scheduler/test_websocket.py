#!/usr/bin/env python3
"""Test the browser interface over websocket. Usage: test_websocket.py HOME [lws]
Without lws, the built-in server on PORT is tested. With lws, libwebsockets on PORT+100."""
import re, select, ssl, subprocess, threading
from common import *
LWS = len(sys.argv) > 2 and sys.argv[2] == "lws"
WSPORT = PORT + 100 if LWS else PORT
closed_ws = False

def ws_read(s):
    h = recvn(s, 2); n = h[1] & 0x7f
    if n == 126: n = struct.unpack(">H", recvn(s, 2))[0]
    elif n == 127: n = struct.unpack(">Q", recvn(s, 8))[0]
    return h[0], recvn(s, n)
def ws_msgs(s, t):
    """Read complete messages (reassembling fragments) for up to t seconds."""
    global closed_ws
    out = []; cur = b""; end = time.time() + t
    s.settimeout(0.3)
    while time.time() < end:
        try:
            h = recvn(s, 2)
        except socket.timeout:
            continue
        except (EOFError, ConnectionResetError):
            closed_ws = True
            break
        try:
            n = h[1] & 0x7f
            if n == 126: n = struct.unpack(">H", recvn(s, 2))[0]
            elif n == 127: n = struct.unpack(">Q", recvn(s, 8))[0]
            s.settimeout(5); p = recvn(s, n); s.settimeout(0.3)
        except (EOFError, ConnectionResetError):
            closed_ws = True
            break
        cur += p
        if h[0] & 0x80:
            out.append((h[0] & 0x0f, cur)); cur = b""
    return out
def statuses(msgs, pid):
    """isim and info of the status messages of job pid."""
    isims = []; infos = []
    for op, p in msgs:
        for e in p.decode(errors="replace").split("$"):
            f = e.split("&")
            if len(f) > 10 and f[0] == str(pid) and f[1] == "STATUS":
                infos.append(int(f[3])); isims.append(int(f[9]))
    return isims, infos
def remove(pid):
    s = tcp(); s.sendall(ints(CMD_REMOVE, pid)); s.close()

if not LWS:
    # 0. authentication and frame parsing of the built-in server
    if not os.path.exists(HOME + "/.aos/htpasswd"):
        s, r = ws_connect(authorize=False); s.close()  # creates the password file
    s, r = ws_connect(authorize=False)
    check(r.startswith(b"HTTP/1.1 401"), "websocket without authorization gets 401"); s.close()
    s, r = ws_connect()
    check(r.startswith(b"HTTP/1.1 101"), "websocket upgrade")
    # a ping and a fragmented message in one write are both handled
    s.sendall(frame(b"hi", opcode=9) + frame(b"0&RES", fin=False) + frame(b"TART;", opcode=0) + frame(b"", opcode=9))
    pongs = []
    s.settimeout(2)
    try:
        while len(pongs) < 2:
            h, p = ws_read(s)
            if h == 0x8A: pongs.append(p)
    except Exception as e:
        print("     ws read:", e)
    check(pongs[:1] == [b"hi"] and len(pongs) == 2, "two pongs for pings around a fragmented message")
    s.sendall(frame(b"", length=1 << 40)[:14])
    check(closed(s), "oversized frame closes"); s.close()
    s, r = ws_connect(); s.sendall(frame(b"abc", mask=False)); check(closed(s), "unmasked frame closes"); s.close()
    s, r = ws_connect(); s.sendall(frame(b"abc", opcode=0)); check(closed(s), "unexpected continuation closes"); s.close()
    s = tcp_raw(); s.sendall(b"GET / HTTP/1.1\r\nUpgrade: websocket\r\n\r\n"); s.recv(200); s.close()
    alive("websocket frames")

def tls(s):
    """Wrap a socket with TLS without verifying the (self-signed) certificate."""
    ctx = ssl.create_default_context(); ctx.check_hostname = False; ctx.verify_mode = ssl.CERT_NONE
    return ctx.wrap_socket(s)
def get(hdr="", https=False, req="GET / HTTP/1.1\r\nHost: x\r\n"):
    """Send a request to WSPORT with extra headers. Return the response header."""
    s = tcp_raw(WSPORT)
    if https: s = tls(s)
    s.sendall((req + hdr + "\r\n").encode())
    r = b""
    s.settimeout(3)
    try:
        while b"\r\n\r\n" not in r:
            c = s.recv(4096)
            if not c: break
            r += c
    except (socket.timeout, ConnectionResetError):
        pass
    s.close()
    return r
if os.path.exists(HOME + "/.aos/htpasswd"):
    basic = "Authorization: Basic %s\r\n" % base64.b64encode(os.environ.get("USER", "nobody").encode() + b":" + password()).decode()

if LWS:
    # 0. authentication of libwebsockets, which uses the password and cookie of the built-in server
    check(get().startswith(b"HTTP/1.1 401"), "lws: page without authorization gets 401")
    check(get("Authorization: Basic %s\r\n" % base64.b64encode(b"x:wrong").decode()).startswith(b"HTTP/1.1 401"), "lws: wrong password gets 401")
    r = get(basic)
    check(r.startswith(b"HTTP/1.1 200"), "lws: page with password")
    cookie = re.search(rb"set-cookie: *(session=[^;\r]+)", r, re.I)
    check(cookie is not None, "lws: page sets the session cookie")
    check(get("Cookie: %s\r\n" % cookie.group(1).decode() if cookie else "").startswith(b"HTTP/1.1 200"), "lws: page with cookie")
    s, r = ws_connect(port=WSPORT, authorize=False); s.close()
    check(not r.startswith(b"HTTP/1.1 101"), "lws: websocket without authorization is refused")
    s = tcp_raw(WSPORT)
    s.sendall(("GET / HTTP/1.1\r\nHost: x\r\nUpgrade: websocket\r\nConnection: Upgrade\r\nSec-WebSocket-Key: %s\r\n"
               "Sec-WebSocket-Version: 13\r\nSec-WebSocket-Protocol: maos-monitor-protocol\r\nCookie: %s\r\n\r\n"
               % (base64.b64encode(os.urandom(16)).decode(), cookie.group(1).decode() if cookie else "")).encode())
    check(recvn(s, 12) == b"HTTP/1.1 101", "lws: websocket with the session cookie"); s.close()
    alive("lws authentication")

if glob.glob(HOME + "/.aos/*.crt"):
    # 0b. https and wss with the certificate in ~/.aos (created by run.sh), on the same port as http
    tag = "lws" if LWS else "built-in"
    check(get(basic, https=True).startswith(b"HTTP/1.1 200"), "%s: https page with password" % tag)
    check(get(https=True).startswith(b"HTTP/1.1 401"), "%s: https page without password gets 401" % tag)
    upgrade = ("GET / HTTP/1.1\r\nHost: x\r\nUpgrade: websocket\r\nConnection: Upgrade\r\nSec-WebSocket-Key: %s\r\n"
               "Sec-WebSocket-Version: 13\r\nSec-WebSocket-Protocol: maos-monitor-protocol\r\n" % base64.b64encode(os.urandom(16)).decode())
    check(get(basic, https=True, req=upgrade).startswith(b"HTTP/1.1 101"), "%s: wss with password" % tag)
    alive("https")

# 1. the monitor receives the status of a job in order
job = subprocess.Popen(["sleep", "120"]); pid = job.pid
w, r = ws_connect(port=WSPORT)
check(r.startswith(b"HTTP/1.1 101"), "upgrade %r" % r[:20])
ws_msgs(w, 1)  # initial messages
m = unix(); m.sendall(ints(CMD_START, pid, 1, 0)); time.sleep(0.2)
m.sendall(b"".join(status(pid, i) for i in range(300)))
m.sendall(ints(CMD_FINISH, pid))
msgs = ws_msgs(w, 3)
isims, infos = statuses(msgs, pid)
check(set(op for op, p in msgs) == {1}, "all monitor messages are text frames")
check(isims == sorted(isims) and len(isims) > 0, "status in order (%d received)" % len(isims))
check(infos and infos[-1] == 11, "last status is finished: %r" % infos[-3:])
m.close(); job.kill(); remove(pid)
alive("ordered status")

# 2. a browser that is slow to read. Either all messages arrive in order, or
# the scheduler closes it and a new connection receives the full status.
job2 = subprocess.Popen(["sleep", "120"]); pid2 = job2.pid
w2, r = ws_connect(port=WSPORT)
w2.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 2048)
ws_msgs(w2, 1)
m = unix(); m.sendall(ints(CMD_START, pid2, 1, 0)); time.sleep(0.2)
m.sendall(b"".join(status(pid2, i) for i in range(20000)))
m.sendall(ints(CMD_FINISH, pid2)); time.sleep(3)
closed_ws = False
msgs = []
for k in range(60):  # until the finished status arrives or the connection is closed
    msgs += ws_msgs(w2, 1)
    if closed_ws or any(b"&STATUS&%d&11&" % pid2 in p for op, p in msgs[-5:]): break
if closed_ws:
    print("     slow client was closed after %d messages; reconnecting" % len(msgs))
    w2.close(); w2, r = ws_connect(port=WSPORT); msgs = ws_msgs(w2, 2)
isims, infos = statuses(msgs, pid2)
check(isims == sorted(isims) and len(isims) > 0, "slow reader: status in order (%d received)" % len(isims))
check(infos and infos[-1] == 11, "slow reader: last status is finished: %r" % infos[-3:])
m.close(); job2.kill(); w2.close(); remove(pid2)
alive("slow reader")

# 3. a ping is answered and a command is handled
w.sendall(frame(b"hi", 9))
check(any(op == 10 and p == b"hi" for op, p in ws_msgs(w, 1)), "pong")
w.sendall(frame(b"0&RESTART;")); time.sleep(0.2)
alive("command")
w.close(); time.sleep(0.2)
alive("monitor close")

def ws_closed(s, t=3):
    """Whether the server closes the websocket (close frame or EOF) within t seconds."""
    global closed_ws
    closed_ws = False
    msgs = ws_msgs(s, t)
    return closed_ws or any(op == 8 for op, p in msgs)

# 4. drawing request for a job that does not exist. The server closes the connection
# so that the browser opens a new one for the next request.
d, r = ws_connect("maos-drawdaemon-protocol", port=WSPORT)
d.sendall(frame(b"%d&DRAW;" % pid))
check(ws_closed(d), "drawing connection for a missing job is closed"); d.close()
alive("draw for missing job")

# 4b. maos (draw()) asks for a new drawing connection through a monitor. When maos
# ends drawing, the server closes the browser connection.
w, r = ws_connect(port=WSPORT)  # monitor with plotting
ws_msgs(w, 1)
m = unix(); m.settimeout(5)
m.sendall(ints(CMD_DRAWCLI, -10001))  # new drawdaemon for draw id 1, as scheduler_socket(0, ...)
check(any(b"-1&DRAW" in p for op, p in ws_msgs(w, 2)), "monitor is asked to open a drawing connection")
d, r = ws_connect("maos-drawdaemon-protocol", port=WSPORT)
d.sendall(frame(b"-1&DRAW;"))
got = recv_int(m) == 0
if got:
    msg, fds, flags, addr = socket.recv_fds(m, 1, 1)
    got = len(fds) == 1
check(got, "draw() receives the drawing connection")
check(not ws_closed(d, 1), "drawing connection stays open while maos draws")
if got: os.close(fds[0])  # maos ends drawing
m.close()
check(ws_closed(d), "drawing connection is closed when maos ends drawing"); d.close(); w.close()
alive("drawing link ended")

# 5. a browser that stops reading while many statuses are sent
job = subprocess.Popen(["sleep", "120"]); pid = job.pid
w, r = ws_connect(port=WSPORT)
w.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 4096)
m = unix(); m.sendall(ints(CMD_START, pid, 1, 0))
t0 = time.time()
for k in range(30):
    m.sendall(b"".join(status(pid, i) for i in range(k * 1000, k * 1000 + 1000)))
alive("stalled client (%.1fs)" % (time.time() - t0))
m.sendall(ints(CMD_FINISH, pid)); m.close(); job.kill()
w.close(); time.sleep(0.5); remove(pid)
alive("stalled client closed")

# 6. removing many finished jobs with one message longer than the receive buffer
# of libwebsockets (1024 bytes), as the browser does for "Clear Finished Jobs".
jobs = [subprocess.Popen(["sleep", "120"]) for k in range(300)]
pids = [j.pid for j in jobs]
socks = []
for p in pids:
    for k in range(100):  # the listen queue of the scheduler fills up
        try:
            m = unix(); break
        except BlockingIOError:
            time.sleep(0.01)
    m.sendall(ints(CMD_START, p, 1, 0)); socks.append(m)
time.sleep(0.5)
for p, m in zip(pids, socks):
    m.sendall(ints(CMD_FINISH, p))
time.sleep(0.5)
for m in socks: m.close()
for j in jobs: j.kill()
w, r = ws_connect(port=WSPORT)
ws_msgs(w, 1)  # initial messages
cmd = b"".join(b"%d&REMOVE;" % p for p in pids)
w.sendall(frame(cmd))
msgs = ws_msgs(w, 3)
removed = set(p for p in pids if 14 in statuses(msgs, p)[1])
check(len(removed) == len(pids), "one message of %d bytes removes all %d jobs (%d removed)" % (len(cmd), len(pids), len(removed)))
w.close()
alive("remove many jobs")
# 6b. The scheduler stays responsive when a peer is slow or stalled: its sockets do not block.
def probe_time():
    """Whether the scheduler answers a probe, and how long it takes."""
    t0 = time.time()
    try:
        s = tcp(); good = probe(s); s.close()
    except Exception:
        good = False
    return good, time.time() - t0
def responsive(tag):
    good, t = probe_time()
    check(good and t < 1, "%s: scheduler responds in %.2fs" % (tag, t))
def drawing_link(w, did, wrap=None):
    """As maos draw(), ask for a new drawing connection with drawing id did, answered by a browser
    (over TLS with wrap=tls). Return the draw() socket, the browser drawing websocket, and the drawing
    socket received by draw()."""
    m = unix(); m.settimeout(5)
    m.sendall(ints(CMD_DRAWCLI, -10000 - did))
    ok_req = any(b"-%d&DRAW" % did in p for op, p in ws_msgs(w, 1))
    d, r = ws_connect("maos-drawdaemon-protocol", port=WSPORT, wrap=wrap)
    d.sendall(frame(b"-%d&DRAW;" % did))
    fd = -1
    try:
        if recv_int(m) == 0:
            msg, fds, flags, addr = socket.recv_fds(m, 1, 1)
            if fds: fd = fds[0]
    except (socket.timeout, OSError):
        pass
    return ok_req, m, d, fd
def entry(payload, cmd=1):
    """A binary drawing message as sent by draw(): DRAW_ENTRY, payload length, draw command, payload."""
    return ints(9999, len(payload), cmd) + payload
w, r = ws_connect(port=WSPORT); ws_msgs(w, 1)
ok_req, m, d, fd = drawing_link(w, 1)
check(ok_req and fd >= 0, "drawing link for the stall tests")
if fd >= 0:
    # a header in two parts is joined
    msg = entry(b"x" * 100)
    os.write(fd, msg[:4]); time.sleep(0.2); os.write(fd, msg[4:])
    check(any(op == 2 and p == msg for op, p in ws_msgs(d, 1)), "a drawing message whose header arrives in two parts is forwarded")
    # a sender that stops in the middle of a message
    msg = entry(b"y" * 100000)
    os.write(fd, msg[:5000]); time.sleep(0.2)
    responsive("drawing message stalled in the middle")
    os.write(fd, msg[5000:])
    got = [p for op, p in ws_msgs(d, 1) if op == 2]
    check(len(got) == 1 and len(got[0]) < len(msg), "the stalled message is forwarded (compressed) once complete")
    # a browser that stops reading while large messages arrive
    d.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 4096)
    stop = []; nsent = [0]
    def sender():
        try:
            while not stop:
                os.write(fd, entry(os.urandom(1 << 20))); nsent[0] += 1
        except OSError:
            pass
    th = threading.Thread(target=sender, daemon=True); th.start()
    time.sleep(3)
    responsive("browser does not read drawing data")
    rss = 0
    if os.environ.get("SCHEDULER_PID"):
        with open("/proc/%s/status" % os.environ["SCHEDULER_PID"]) as f:
            rss = int(f.read().split("VmRSS:")[1].split()[0]) // 1024
    check(nsent[0] > 100 and rss < 200, "slow browser: old drawing data is dropped (%d MB sent, scheduler uses %d MB)" % (nsent[0], rss))
    stop.append(1)
    os.close(fd)
m.close(); d.close()
alive("slow drawing peers")
def valid_frames(s, t):
    """Read frames for t seconds and check that the stream is not corrupted: binary messages (which may be
    fragmented) whose payload is zstd compressed or a drawing message. Return (messages, valid)."""
    s.settimeout(t); n = 0; end = time.time() + t; start = True
    try:
        while time.time() < end:
            h = recvn(s, 2)
            op = h[0] & 0x0f
            if h[0] & 0x70 or h[1] & 0x80 or op != (2 if start else 0): return n, False
            ln = h[1] & 0x7f
            if ln == 126: ln = struct.unpack(">H", recvn(s, 2))[0]
            elif ln == 127: ln = struct.unpack(">Q", recvn(s, 8))[0]
            if ln > (1 << 22): return n, False
            p = recvn(s, ln)
            if start and p[:4] != b"\x28\xb5\x2f\xfd" and p[:4] != ints(9999): return n, False
            start = bool(h[0] & 0x80)
            if start: n += 1
    except socket.timeout:
        pass
    except (ssl.SSLError, EOFError, ConnectionResetError):  # closed by the server, e.g., after a TLS error
        return n, False
    return n, True
if glob.glob(HOME + "/.aos/*.crt"):
    # 6b2. over TLS (wss), a browser that pauses while many plots (a few kB each when compressed, a single
    # TLS record) arrive: dropping messages must not corrupt the stream. The message being written is kept,
    # as OpenSSL may hold part of it after a partial write.
    ok_req, m, d, fd = drawing_link(w, 7, wrap=tls)
    check(ok_req and fd >= 0, "wss drawing link for the slow browser test")
    if fd >= 0:
        d.setsockopt(socket.SOL_SOCKET, socket.SO_RCVBUF, 65536)
        stop = []
        def sender2():
            try:
                while not stop:
                    os.write(fd, entry(os.urandom(4096) * 25))
            except OSError:
                pass
        th = threading.Thread(target=sender2, daemon=True); th.start()
        time.sleep(3)
        responsive("wss browser does not read drawing data")
        nframe, valid = valid_frames(d, 4)
        check(valid and nframe > 0, "wss stream of a slow browser is valid after dropping messages (%d frames)" % nframe)
        stop.append(1)
        os.close(fd)
    m.close(); d.close()
    alive("slow wss browser")
# two draw() requests at the same time are both answered
ok1, m1, d1, fd1 = drawing_link(w, 2)
ok2, m2, d2, fd2 = drawing_link(w, 3)
check(ok1 and ok2 and fd1 >= 0 and fd2 >= 0, "two draw() requests are both answered")
for fd in (fd1, fd2):
    if fd >= 0: os.close(fd)
for s in (m1, m2, d1, d2): s.close()
# the request is sent to all browser monitors
w2, r = ws_connect(port=WSPORT); ws_msgs(w2, 1)
m = unix(); m.settimeout(5); m.sendall(ints(CMD_DRAWCLI, -10004))
check(any(b"-4&DRAW" in p for op, p in ws_msgs(w, 1)) and any(b"-4&DRAW" in p for op, p in ws_msgs(w2, 1)),
      "a drawing request is sent to all browser monitors")
m.close(); w.close(); w2.close()
alive("drawing requests")

# 6b3. A browser that drops without a websocket close (e.g., it loses the network) and asks DRAW again for the
# pid of maos takes over the drawing link, which the scheduler keeps for a minute with the plots sent
# meanwhile, so that maos keeps drawing. A clean close ends the link.
def maos_alive(fd, t=0.5):
    """Whether the scheduler keeps the drawing socket fd of maos open: it sends nothing here, so it is
    readable only at EOF."""
    r, _, _ = select.select([fd], [], [], t)
    return not r
if not LWS:
    w, r = ws_connect(port=WSPORT); ws_msgs(w, 1)
    ok_req, m, d, fd = drawing_link(w, 8)
    check(ok_req and fd >= 0, "drawing link for the reconnect tests")
    if fd >= 0:
        os.write(fd, entry(ints(424242), 24))  # DRAW_PID, as draw_hello()
        ws_msgs(d, 0.5)
        d.setsockopt(socket.SOL_SOCKET, socket.SO_LINGER, struct.pack("ii", 1, 0)); d.close()  # reset
        time.sleep(0.2)
        plot = entry(b"p" * 100); os.write(fd, plot)
        check(maos_alive(fd), "the drawing link is kept when the browser drops")
        d, r = ws_connect("maos-drawdaemon-protocol", port=WSPORT)
        d.sendall(frame(b"424242&DRAW;"))
        got = [p for op, p in ws_msgs(d, 1) if op == 2]
        check(got == [plot], "the reconnecting browser receives the plot sent while it was away")
        plot = entry(b"q" * 100); os.write(fd, plot)
        got = [p for op, p in ws_msgs(d, 1) if op == 2]
        check(got == [plot], "and the following plots")
        d.sendall(frame(b"", opcode=8)); ws_msgs(d, 0.5); d.close()
        check(not maos_alive(fd, 2), "a clean close of the browser ends the drawing link")
        os.close(fd)
    m.close()
    ok_req, m, d, fd = drawing_link(w, 9)
    if fd >= 0:
        os.write(fd, entry(ints(424243), 24)); ws_msgs(d, 0.5); d.close()
        check(maos_alive(fd, 55) and not maos_alive(fd, 10),
              "the drawing link is closed when no browser reconnects within a minute")
        os.close(fd)
    m.close(); w.close()
    alive("drawing reconnect")

# 6c. A drawing request goes to the monitor in use (ACTIVE), or the one chosen with "send plots here".
def request(did, monitors, t=1):
    """As draw(), ask for a new drawing connection. Return the draw() socket and which monitors got the request."""
    m = unix(); m.settimeout(5)
    m.sendall(ints(CMD_DRAWCLI, -10000 - did))
    got = [any(b"-%d&DRAW" % did in p for op, p in ws_msgs(x, t)) for x in monitors]
    return m, got
def done(m):
    m.close(); time.sleep(0.2)  # the scheduler removes the waiting request
w1, r = ws_connect(port=WSPORT); w2, r = ws_connect(port=WSPORT)
ws_msgs(w1, 0.5); ws_msgs(w2, 0.5)
w1.sendall(frame(b"1&ACTIVE;")); time.sleep(0.1); w2.sendall(frame(b"1&ACTIVE;")); time.sleep(0.2)
m, got = request(11, [w1, w2])
check(got == [False, True], "the request goes to the monitor used last: %r" % got)
got1 = any(b"-11&DRAW" in p for op, p in ws_msgs(w1, 4))
check(got1, "the others are asked when it does not answer within 3 seconds")
done(m)
w2.sendall(frame(b"0&ACTIVE;")); time.sleep(0.2)
m, got = request(12, [w1, w2]); done(m)
check(got == [True, False], "a hidden monitor is not chosen: %r" % got)
w1.sendall(frame(b"2&ACTIVE;")); time.sleep(0.1); w2.sendall(frame(b"1&ACTIVE;")); time.sleep(0.2)
m, got = request(13, [w1, w2]); done(m)
check(got == [True, False], "send plots here wins over a more recent use: %r" % got)
w2.sendall(frame(b"2&ACTIVE;")); time.sleep(0.2)
m, got = request(14, [w1, w2]); done(m)
check(got == [False, True], "send plots here in another monitor replaces it: %r" % got)
w2.sendall(frame(b"3&ACTIVE;")); time.sleep(0.1); w1.sendall(frame(b"1&ACTIVE;")); time.sleep(0.2)
m, got = request(15, [w1, w2]); done(m)
check(got == [True, False], "after cancelling, the monitor used last is chosen: %r" % got)
# a GTK monitor (TCP protocol) gets the version and reports its activity with CMD_ACTIVE
g = unix(); g.settimeout(2)
g.sendall(ints(CMD_MONITOR, 1 | 2 | -2**31))
check(recvn(g, 12) == ints(13, 55, 0), "the GTK monitor receives MON_VERSION 55")
g.sendall(ints(CMD_ACTIVE, 1)); time.sleep(0.2)
m, got = request(16, [w1, w2])
data = b""
g.settimeout(0.5)
try:
    while True:
        c = g.recv(65536)
        if not c: break
        data += c
except socket.timeout:
    pass
check(got == [False, False] and ints(2, 0, -16) in data, "the request goes to the GTK monitor used last: %r" % got)
done(m)
g.close()
# A drawing connection saved when maos exits is reused only when the monitor that opened it is in use.
# Otherwise draw() asks for a new one, which goes to the monitor in use.
w2.sendall(frame(b"0&ACTIVE;")); w1.sendall(frame(b"1&ACTIVE;")); time.sleep(0.2)
m, got = request(21, [w1, w2])
d, r = ws_connect("maos-drawdaemon-protocol", port=WSPORT)
d.sendall(frame(b"-21&DRAW;"))
fd = -1
if recv_int(m) == 0:
    msg, fds, flags, addr = socket.recv_fds(m, 1, 1)
    if fds: fd = fds[0]
m.close()
check(got == [True, False] and fd >= 0, "the monitor in use opens the drawing connection: %r" % got)
def save(fd):
    """As draw() when maos exits, save the drawing connection with session id 21."""
    s = unix(); s.sendall(ints(CMD_DRAWCLI, 21)); socket.send_fds(s, [b"\0"], [fd]); os.close(fd)
    time.sleep(0.2); s.close()
def reuse():
    """As draw() when maos starts, ask for the saved drawing connection. Return it, or -1."""
    s = unix(); s.sendall(ints(CMD_DRAWCLI, -21)); fd = -1
    if recv_int(s) == 0:
        msg, fds, flags, addr = socket.recv_fds(s, 1, 1)
        if fds: fd = fds[0]
    s.close()
    return fd
if fd >= 0:
    save(fd); fd = reuse()
    check(fd >= 0, "the saved drawing connection is reused while its monitor is in use")
if fd >= 0:
    save(fd)
    w2.sendall(frame(b"1&ACTIVE;")); time.sleep(0.2)
    fd = reuse()
    check(fd < 0, "the saved drawing connection is not reused when another monitor is in use")
    w2.sendall(frame(b"0&ACTIVE;")); w1.sendall(frame(b"0&ACTIVE;")); time.sleep(0.2)
    fd = reuse()
    check(fd >= 0, "the saved drawing connection is reused when no monitor is in use")
    check(not ws_closed(d, 0.5), "the drawing connection stays open while it is saved")
    if fd >= 0: os.close(fd)
d.close(); w1.close(); w2.close()
# With no monitor in use, all are asked, except hidden ones while another monitor is not hidden.
time.sleep(0.2)
w1, r = ws_connect(port=WSPORT); w2, r = ws_connect(port=WSPORT)
ws_msgs(w1, 0.5); ws_msgs(w2, 0.5)
w1.sendall(frame(b"0&ACTIVE;")); time.sleep(0.2)
m, got = request(22, [w1, w2]); done(m)
check(got == [False, True], "a hidden monitor is not asked while another is not hidden: %r" % got)
w2.sendall(frame(b"0&ACTIVE;")); time.sleep(0.2)
m, got = request(23, [w1, w2]); done(m)
check(got == [True, True], "hidden monitors are asked when all are hidden: %r" % got)
w1.close(); w2.close()
alive("monitor in use")
if not LWS:
    # unauthenticated clients that stop in the middle of a request or TLS handshake
    s1 = tcp_raw(); s1.sendall(b"GET / HTTP/1.1\r\nHo"); time.sleep(0.3)
    responsive("partial http request")
    s2 = tcp_raw(); s2.sendall(b"\x16\x03\x01\x00"); time.sleep(0.3)
    responsive("partial TLS handshake")
    s1.close(); s2.close()
    alive("partial requests")
finish()
