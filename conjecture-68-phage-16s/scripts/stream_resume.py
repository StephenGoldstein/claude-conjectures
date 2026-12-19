import sys, urllib.request, time

# Bulletproof HTTP Range-resuming streamer to stdout (never drops mid-file on EBI FTP!)
url = sys.argv[1]
max_bytes = int(sys.argv[2]) if len(sys.argv) > 2 else 0
pos = 0
chunk = 1 << 18 # 256 KB
out = sys.stdout.buffer
retries = 0

while True:
    if max_bytes and pos >= max_bytes:
        break
    req = urllib.request.Request(url)
    if max_bytes:
        req.add_header("Range", f"bytes={pos}-{max_bytes-1}")
    elif pos > 0:
        req.add_header("Range", f"bytes={pos}-")
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            status = getattr(resp, "status", 200)
            if pos > 0 and status == 200:
                # Server ignored range; abort
                break
            while True:
                data = resp.read(chunk)
                if not data:
                    # Check if we hit actual EOF or truncated
                    cl = resp.headers.get("Content-Length")
                    cr = resp.headers.get("Content-Range")
                    if cr and "/" in cr:
                        tot = int(cr.split("/")[-1])
                        if pos >= tot or (max_bytes and pos >= max_bytes):
                            sys.exit(0)
                    elif cl and pos >= int(cl):
                        sys.exit(0)
                    elif not cl and not cr:
                        sys.exit(0)
                    break
                out.write(data)
                pos += len(data)
                retries = 0
                if max_bytes and pos >= max_bytes:
                    out.flush()
                    sys.exit(0)
    except BrokenPipeError:
        sys.exit(0)
    except Exception as e:
        retries += 1
        if retries > 12:
            sys.stderr.write(f"stream_resume gave up at {pos}: {e}\n")
            sys.exit(1)
        time.sleep(min(5, retries))
