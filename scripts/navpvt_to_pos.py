"""
Write the receiver's own NAV-PVT solution (RTK fix / float when it ran RTK) as an RTKLIB-style .pos file,
the reference format read by compare_rtk.py and sat_quality.py.

Q: 1 = RTK fixed, 2 = RTK float (carrSoln), 4 = differential (diffSoln), 5 = single.
sdn = sde = horizontal accuracy / sqrt(2), sdu = vertical accuracy (receiver's own estimates).
Time: GPS time of week from iTOW, written as GPST date + time of day.

Example:
    python scripts/navpvt_to_pos.py dataGPS/gps2_COM24.ubx data/MyData/030926/gps2_COM24_navpvt_rtk.pos
"""
import datetime
import os
import struct
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ubx_pvt import iter_ubx  # noqa: E402


def main():
    src, dst = sys.argv[1], sys.argv[2]
    buf = open(src, "rb").read()
    rows = {}
    for cls, mid, p in iter_ubx(buf):
        if cls != 0x01 or mid != 0x07 or len(p) != 92:
            continue
        itow, year, month, day = struct.unpack_from("<IHBB", p, 0)
        fix, flags, nsv = p[20], p[21], p[23]
        if fix != 3 or not flags & 1:
            continue
        lon, lat, h_ell = (struct.unpack_from("<i", p, o)[0] for o in (24, 28, 32))
        h_acc, v_acc = (struct.unpack_from("<I", p, o)[0] * 1e-3 for o in (40, 44))
        carr = flags >> 6
        q = 1 if carr == 2 else 2 if carr == 1 else 4 if flags & 2 else 5
        # GPS date: the UTC date of the epoch, GPS time of day from iTOW (GPS week starts Sunday 00:00 GPST)
        utc_day = datetime.date(year, month, day)
        dow = (utc_day.weekday() + 1) % 7
        tod = itow / 1000.0 - dow * 86400
        if tod < 0:                       # UTC still on the previous day, GPST already past midnight
            utc_day += datetime.timedelta(days=1)
            tod += 86400
        rows[itow] = (utc_day, tod, lat * 1e-7, lon * 1e-7, h_ell * 1e-3, q, nsv, h_acc / 2 ** 0.5, v_acc)
    with open(dst, "w") as f:
        f.write(f"% receiver solution from UBX-NAV-PVT of {os.path.basename(src)}; "
                "Q: 1 fix, 2 float, 4 dgps, 5 single\n")
        f.write("%  GPST                  latitude(deg) longitude(deg)  height(m)   Q  ns   sdn(m)   sde(m)   sdu(m)\n")
        for itow in sorted(rows):
            d, tod, la, lo, h, q, ns, sh, sv = rows[itow]
            hh, rem = divmod(tod, 3600)
            mm, ss = divmod(rem, 60)
            f.write(f"{d:%Y/%m/%d} {int(hh):02d}:{int(mm):02d}:{ss:06.3f}   {la:.9f}  {lo:.9f}  {h:9.4f}  "
                    f"{q:2d} {ns:3d} {sh:8.4f} {sh:8.4f} {sv:8.4f}\n")
    qs = [r[5] for r in rows.values()]
    print(f"{len(rows)} epochs -> {dst}  (fix {qs.count(1)}, float {qs.count(2)}, dgps {qs.count(4)}, single {qs.count(5)})")


if __name__ == "__main__":
    main()
