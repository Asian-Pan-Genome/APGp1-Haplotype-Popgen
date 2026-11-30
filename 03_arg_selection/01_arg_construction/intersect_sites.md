Commands to get the intersected sites between the long-read and short-read datasets (assembly vs. NGS).
Input: IGD files for each dataset.

Run script to find the intersection, and emit `${LR}.intersect.txt` and `${SR}.intersect.txt` (where `${LR}` is a shell variable, etc.):

```
python igd_intersect_sites.py 03/LR/${LR}.igd 03/SR/${SR}.igd
```

Create the two downsampled IGDs using only intersection sites:
```
igdtools 03/LR/${LR}.igd --sites ${LR}.intersect.txt -o 04/LR/${LR}.intersect.igd
igdtools 03/SR/${SR}.igd --sites ${SR}.intersect.txt -o 04/SR/${SR}.intersect.igd
``` 

Then use `make_args.py` to create ARGs, just like for the non-intersected dataset.
