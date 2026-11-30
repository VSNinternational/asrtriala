
To report bugs and new features, please send a message to *salvador.gezan@vsni.co.uk*

**TODO**:

- [ ] ...

### ASRtriala 1.0.4  - September 2nd

##### Improvements:

The minimum version of R required is now 4.2.0, reflecting the use of the
native pipe placeholder syntax in `fit.met`.

##### New Features:

Nil

##### Bug Fixes:

Plots produced by `stability` no longer emit a deprecation warning under
ggplot2 3.5.0 and above. The `label.size` argument of `geom_label`, which
controls the width of the label border, was replaced by `linewidth`. The
appearance of the plots is unchanged.

Removed a misplaced `label` argument from the `ggplot` calls in `stability`.
It sat outside `aes()` and was therefore never part of the plot mapping, but
produced a warning under ggplot2 4.0.0.

Corrected a typo in the documentation of the `pcs` argument of `gbiplot`.


### ASRtriala 1.0.3  - July 1st

##### Improvements:

New set of models added to analyse unreplicated trials.

Now function `select.single` can be ~10 times faster if a subset of the criteria
are requested via `criteria == "simplified" which enables faster model testing.

Function `select.met` can be ~3 times faster as only required code to get the
metrics is being executed.

Function `select.met` now also reports failing models with the error message.

Function `fit.single` no longer reorders the data internally, which can save
memory and make it easier to track the data.

Function `fit.single` now reports the appropriate error message when model fails.

The `audit.single` function now has a new argument `trial.plot` to control if 
the plot should be produced.

Function `stability` can now report several methods at once.

`fit.sigle` and `fit.met` now return the BLUPs associated to the `gen` term.

##### New Features:

`fit.single` now produces the predictions of genotypes across all the trials/
environments.

Object with error messages now added to `$error` in `fit.single` and `fit.met`.

`gbiplot` now returns the data used to generate the biplot along with it.

In `gbiplot` and `fa.summary` plot can be requested via the `plot` argument.


##### Bug Fixes:

Nil

### ASRtriala 1.0.1 - May 9th

##### New Features:

* Argument `pworkspace` has been added to function `fit.single`
(as in `select.single`) to control memory usage in the internally called
`predict.asreml` function.

##### Bug Fixes:

* A bug in function `stability` that was only allowing argument `resp` to have
`predictec.value` as value has been fixed (reported by Johan S. Aparicio).

* In `fa.summary`, the collection of the requested genotype from the data has
been improved (reported by Dr Andrew F. Bowerman).
