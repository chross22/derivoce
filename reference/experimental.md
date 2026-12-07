# Note, once per session, that a function is experimental

The note is raised first thing in each experimental function. Only the
call the user made is announced. An experimental function used inside
another, as
[`scotian_shelf_inflow()`](https://camilleross.org/derivoce/reference/scotian_shelf_inflow.md)
uses
[`section_transport()`](https://camilleross.org/derivoce/reference/section_transport.md),
adds nothing to the note its caller already gave.

## Usage

``` r
experimental(name)
```

## Arguments

- name:

  the function's name

## Value

`NULL`, invisibly; signals a message of class `derivoce_experimental`
the first time per session
