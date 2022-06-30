#!/usr/bin/env python

import PySimpleGUI as sg

from main import Schemes


def main():

    # All the stuff inside your window.
    names = [
        [sg.Text("Number of pools")],
        [sg.Text("Number of replicates")],
        [sg.Text("Overlap size")],
        [sg.Text("Number of compounds (optional)")],
        [sg.Text("Cap (optional)")],
        [sg.Text("Seed (optional)")]
    ]

    inputs = [
        [sg.InputText(key="pools",)],
        [sg.InputText(key="repl")],
        [sg.InputText(key="overlap")],
        [sg.InputText(key="drugs")],
        [sg.InputText(key="cap")],
        [sg.InputText("42", key="seed")]
    ]

    layout = [
        [sg.Column(names), sg.Column(inputs)], 
        [sg.InputText('', 
                      do_not_clear=False, 
                      visible=False, 
                      key='OK', 
                      enable_events=True), 
         sg.FileSaveAs('OK', key="filename"), 
         sg.Button("Cancel")]
    ]

    # Create the Window
    window = sg.Window('Pooling scheme', layout)
    # Event Loop to process "events" and get the "vals" of the inputs
    while True:
        event, vals = window.read()
        # if user closes window or clicks cancel
        # print()
        if event in (sg.WIN_CLOSED, 'Cancel'):
            break
        if event == "OK":
            necessary = ["pools", "repl", "overlap"]
            if all([vals[x] for x in necessary]):
                vals["cap"] = int(vals["cap"]) if vals["cap"] else None
                vals["seed"] = int(vals["seed"]) if vals["seed"] else None
                vals["drugs"] = int(vals["drugs"]) if vals["drugs"] else None
                s = Schemes(
                        int(vals["pools"]), 
                        int(vals["repl"]),
                        int(vals["overlap"]),
                        cap=vals["cap"],
                        seed=vals["seed"]
                    )
                s.get_new_scheme(num_drugs=vals["drugs"], 
                                 save=vals["filename"])
                break
            else:
                sg.popup("Some parameters are missing! "
                         "Number of pools, number of replicates "
                         "and overlap size is needed")
    
    window.close()
    

if __name__ == "__main__":
    main()
