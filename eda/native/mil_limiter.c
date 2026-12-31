/* Independent host-executed illustrative discharge limiter; not production firmware. */
#include <math.h>
int limiter(double soc,double voltage,double requested,int valid,double soc_min,double voltage_min,double cap,double *command) {
    if (!command || !isfinite(soc) || !isfinite(voltage) || !isfinite(requested) ||
        !isfinite(soc_min) || !isfinite(voltage_min) || !isfinite(cap) ||
        soc<0 || soc>1 || voltage<0 || requested<0 || (valid!=0 && valid!=1) ||
        soc_min<0 || soc_min>=1 || voltage_min<=0 || cap<=0) return -1;
    if (!valid || soc<=soc_min || voltage<=voltage_min) {*command=0;return 1;}
    *command=requested < cap ? requested : cap;
    return 0;
}
