"""Generate the Pass 4 job list: KEY TAG JOB... per line (for xargs -P)."""
SP = [('HP2', '-41/2', 384), ('OP2', '-81/2', 1536), ('HP3', '-41/2', 640), ('CP6', '-25/2', 512)]
for key, L, T in SP:
    tag = 0
    def out(*jobs):
        global tag
        print(key, 't%03d' % tag, *jobs); tag += 1
    ch = 16
    for y in range(0, T, ch):
        out('H,%s,%d,%s,%d' % (L, y, L, y + ch))
        out('W,1/2,%d,1/2,%d' % (y, y + ch))
    Lf = int(L.split('/')[0]) // 2
    x = Lf
    while x < 0:
        x1 = min(x + 4, 0)
        out('H,%d,%d,%d,%d' % (x, T, x1, T)) if x != Lf else out('H,%s,%d,%d,%d' % (L, T, x1, T))
        x = x1
    out('H,0,%d,1/2,%d' % (T, T))
    for i in range(8):
        out('R,%s,1/2,%d,8' % (L, i))
