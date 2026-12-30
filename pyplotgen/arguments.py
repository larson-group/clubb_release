"""Define the PyPlotGen CLI so the dashboard can read help without loading plotting libraries."""

import argparse


def build_parser(prog=None):
    """Return the same argument parser for command-line runs and the gallery option list."""
    parser = argparse.ArgumentParser(prog=prog, add_help=False, allow_abbrev=False)
    parser.add_argument("-h", "-help", action="help", help="Show this help and exit.")
    parser.add_argument('-replace', dest='replace', help="If the output folder already exists, replace it with the new one.",
                        action="store_true")
    parser.add_argument('-les', dest='les', help="Plot LES dependent_data for comparison.", action="store_true")
    parser.add_argument('-e3sm', dest='e3sm',
                        help="Plot E3SM dependent_data for comparison. Pass a folder in with this option. This "
                             "folder must contain the e3sm nc files in the root directory, "
                             "where each filename is the name of the clubb case to plot it with. E.g. "
                             "name a file dycoms2_rfo2_ds.nc to plot it with that clubb case.",
                        action="store",
                        default=[], nargs='+')
    parser.add_argument('-plot_golaz_best', dest='plot_golaz_best', help="Plot Chris Golaz Best Ever dependent_data for comparison.",
                        action="store_true")
    parser.add_argument('-plot_hoc_2005', dest='plot_hoc_2005', help="Plot !HOC 12/17/2015 dependent_data for comparison.",
                        action="store_true")
    parser.add_argument('-all_best', dest='all_best',
                        help="Same as -lgd. Plots LES, Golaz Best Ever, and HOC 2005 dependent_data for comparison.",
                        action="store_true")
    parser.add_argument('-zip', dest='zip', help="Output dependent_data into a compressed zip file.", action="store_true")
    parser.add_argument('-show_alphabetic_id', dest='show_alphabetic_id', help="Add an identifying character to the top right of a panel.",
                        action="store_true")
    parser.add_argument('-thin', dest='thin', help="Plot using thin solid lines.", action="store_true")
    parser.add_argument('-no_legends', dest='no_legends', help="Plot without legend boxes defining the line types.", action="store_true")
    parser.add_argument('-plot_budgets', dest='plot_budgets', help="Plot all defined budgets of moments.",
                        action="store_true")
    parser.add_argument('-lumped_buoy_budgets', dest='lumped_buoy_budgets', help="Lump together wpxp_bp and wpxp_pr3 terms in CLUBB's budgets.",
                        action="store_true")
    parser.add_argument('-background_rcm', dest='background_rcm', help="Show a height-based 'contour' plot of time-averaged rcm behind CLUBB profiles.",
                        action="store_true")
    parser.add_argument('-plot_subcolumns', dest='plot_subcolumns', help="Plot all defined subcolumns.",
                        action="store_true")
    parser.add_argument('-time_height_plots', dest='time_height_plots',
                        help="Instead of averaged profiles, create contour plots from 2d data." +
                             " Cannot be used with -m.",
                        action="store_true")
    parser.add_argument('-movies', dest='movies',
                        help="Instead of averaged profiles, plot animations of time steps. Cannot be used with -t, " +
                             "-pdf, -eps, or -svg. FRAMES_PER_SECOND can be adjusted in " +
                             "config/Style_definitions.py.",
                        action="store", nargs='?', const='mp4', choices=['mp4','avi'])
    parser.add_argument('-bu_morr', dest='bu_morr',
                        help="For morrison microphysics: breaks microphysical source terms into component processes",
                        action="store_true")
    parser.add_argument('-benchmark_only', dest='benchmark_only',
                        help="Prevents autoplotting of clubb's default output folder when no input folders are "
                             "specified. This results in only plotting the benchmark output, though this "
                             "output doesn't guarantee all text fields or plots are filled.",
                        action="store_true")
    parser.add_argument('-diff', dest='diff', help="Plot the difference between two clubb folders", action="store")
    parser.add_argument('-clubb', dest='clubb', help="Input folder(s) containing clubb netcdf data.", action="store",
                        default=[], nargs='+')
    parser.add_argument('-sam', dest='sam', help="Input folder(s) containing sam netcdf data.", action="store",
                        default=[], nargs='+')
    parser.add_argument('-cam', dest='cam', help="Input folder(s) containing cam netcdf data.", action="store",
                        default=[], nargs='+')
    parser.add_argument('-wrf', dest='wrf', help="Input folder(s) containing wrf netcdf data.", action="store",
                        default=[], nargs='+')
    parser.add_argument('-output_dir', dest='output', help="Name of folder to create and store plots into.", action="store",
                        default="./output", metavar='DIR')
    parser.add_argument('-nightly', dest='nightly', help="Apply special parameters only relevant when running as part of a nightly "
                                          "test. "
                                          "This is currently limited to disabling case output if not all models have"
                                          "data for a given case. E.g. this prevents wrf plots from including cases "
                                          "that "
                                          "only have clubb plots and no wrf plots. Do not plot this with clubb-only "
                                          "plots, just plot clubb normally for clubb nightly tests.",
                        action="store_true")
    parser.add_argument('-serial', dest='disable_multithreading', help="Generate plots serially instead of using the process pool.", action="store_true")
    parser.add_argument('-high_quality', dest='high_quality',
                        help="Outputs higher resolution images. The dpi used for hi resolution images"
                             " can be customized in Style_definitions.py",
                        action="store_true")
    parser.add_argument('-svg', dest='svg',
                        help="Outputs images to a lossless vector-graphics format .svg  instead of a rasterized image "
                             "like png.This argument is not compatible with -eps or -pdf. "
                             "Note that some browsers may have difficulty displaying this format.",
                        action="store_true")
    parser.add_argument('-eps', dest='eps',
                        help="Outputs images to Encapsulated PostScript eps instead of a rasterized image "
                             "like png. This argument is not compatible with -svg or -pdf. "
                             "Note that some browsers may have difficulty displaying this format.",
                        action="store_true")
    parser.add_argument('-pdf', dest='pdf',
                        help="In addition to pyplotgen's regular output, this also generates a pdf file from the "
                             "plots.html output. Note that this argument depends on wkhtmltopdf. To install wkhtmltopdf"
                             " please visit this page: "
                             "https://github.com/JazzCore/python-pdfkit/wiki/Installing-wkhtmltopdf",
                        action="store_true")
    parser.add_argument('-pdf_filesize_limit', dest='pdf_filesize_limit', help="Adjust pdf filesize so that it is no larger than the given size "
                                                     "in MB. Note that this argument only works if -pdf is also "
                                                     "specified",
                        action="store", type=int)
    parser.add_argument('-cases', dest='cases', help="Case names separated by spaces or commas. Only these cases are plotted. Each "
                                        "casename specified must match the 'name' parameter of the case's definition "
                                        "Case_definitions.py. E.g. -cases bomex arm wangara",
                        action="store",
                        default=[], nargs='+')
    parser.add_argument('-priority_variables', dest='priority_variables', help="Plot only variables with the 'priority' key.",
                        action="store_true")
    parser.add_argument('-sam_style_budgets', dest='sam_style_budgets', help="Lump together certain CLUBB budget terms so that the relevant "
                                                    "CLUBB budgets look comparable to SAM's budgets.",
                        action="store_true")
    return parser
