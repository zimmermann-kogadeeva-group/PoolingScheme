#!/usr/bin/env python

import PySimpleGUI as sg

from main import Schemes


def main():

    # All the stuff inside your window.
    names = [
        [sg.Text("Number of compounds")],
        [sg.Text("Number of pools")],
        [sg.Text("Number of replicates")],
        [sg.Text("Overlap Size")],
        [sg.Text("Filename")],
        [sg.Text("Cap")],
        [sg.Text("Seed")]
    ]

    values = [
        [sg.InputText(key="drugs")],
        [sg.InputText(key="pools")],
        [sg.InputText(key="repl")],
        [sg.InputText(key="overlap")],
        [sg.InputText(key="filename")],
        [sg.InputText(key="cap")],
        [sg.InputText("42", key="seed")]
    ]

    layout = [
        [sg.Column(names), sg.Column(values)], 
        [sg.Button("OK"), sg.Button("Cancel")]
    ]

    # Create the Window
    window = sg.Window('Pooling scheme', layout)
    # Event Loop to process "events" and get the "values" of the inputs
    while True:
        event, values = window.read()
        # if user closes window or clicks cancel
        if event == sg.WIN_CLOSED or event == 'Cancel':
            break
        if event == "OK":
            values["cap"] = int(values["cap"]) if values["cap"] else None
            values["seed"] = int(values["seed"]) if values["seed"] else None
            values["drugs"] = int(values["drugs"]) if values["drugs"] else None
            s = Schemes(
                    int(values["pools"]), 
                    int(values["repl"]),
                    int(values["overlap"]),
                    cap=values["cap"],
                    seed=values["seed"]
                )
            s.get_new_scheme(num_drugs=values["drugs"], 
                             save=values["filename"])
            break
    
    window.close()
    

if __name__ == "__main__":
    main()
