# Top-level functions of the core group: splitting.m, blowup.m, resampling.m,
# sing.m, chebfunroot.m.

"""
    splitting(on_off)
    state = splitting(; nargout = 1)

Port of splitting.m: `splitting("on")` / `splitting("off")` set the default
splitting preference (deprecated syntax; use
`chebfunpref_setDefaults("splitting", true)`).  `splitting()` displays the
current state; with `nargout = 1` the previous state ("on"/"off") is returned.
"""
function splitting(on_off = nothing; nargout::Int = on_off === nothing ? 0 : 0)
    splitState = false
    if nargout > 0 && on_off === nothing
        # Return current splitting state:
        splitState = mtrue(chebfunpref().splitting)
    elseif on_off === nothing
        # Display splitting state:
        if mtrue(chebfunpref().splitting)
            println("SPLITTING is currently ON.")
        else
            println("SPLITTING is currently OFF.")
        end
    else
        # Throw a warning:
        cheb_warn("CHEBFUN:splitting:deprecated",
                  "The syntax 'splitting on' is deprecated.\n" *
                  "Please see CHEBFUNPREF documentation for further details.")
        # But only throw it once:
        warning_off("CHEBFUN:splitting:deprecated")

        if nargout > 0
            splitState = mtrue(chebfunpref().splitting)
        end

        if _chebfun_streq(on_off, "on") || on_off === true
            chebfunpref_setDefaults("splitting", true)
        elseif _chebfun_streq(on_off, "off") || on_off === false
            chebfunpref_setDefaults("splitting", false)
        else
            cheb_error("CHEBFUN:splitting:UnknownOption",
                       "Unknown splitting option: only ON and OFF are valid options.")
        end
    end

    if nargout > 0
        return splitState ? "on" : "off"
    end
    return nothing
end

"""
    blowup(on_off)
    state = blowup(; nargout = 1)

Port of blowup.m: `blowup(0)` / `blowup("off")`: bounded functions only
(default); `blowup(1)` / `blowup("on")`: poles are permitted; `blowup(2)`:
blowup of arbitrary orders permitted (experimental).  (Deprecated; use the
`"blowup"` constructor option or `chebfunpref_setDefaults`.)  `blowup()`
displays the current state; with `nargout = 1` the previous state (0, 1 or 2)
is returned.
"""
function blowup(on_off = nothing; nargout::Int = 0)
    # This is default behavior for "blowup on":
    default = 1

    # Parse the inputs if they are a string:
    if on_off isa AbstractString || on_off isa Symbol
        s = lowercase(String(on_off))
        if s == "on"
            on_off = default
        elseif s == "off"
            on_off = 0
        elseif s in ("0", "1", "2")
            on_off = parse(Int, s)
        else
            cheb_error("CHEBFUN:blowup:charIn", "Unknown string input to BLOWUP().")
        end
    end

    blowupState = 0
    if nargout > 0 && on_off === nothing
        # Simply return the state:
        blowupState = _blowup_getBlowupState()
    elseif on_off === nothing
        # Display the information:
        st = _blowup_getBlowupState()
        if st == 0
            println("BLOWUP = 0: Bounded functions only")
        elseif st == 1
            println("BLOWUP = 1: Poles are permitted (integer order)")
        elseif st == 2
            println("BLOWUP = 2: Blowup of integer or non-integer orders permitted (experimental)")
        end
    else
        # Adjust the state:

        # Throw a warning:
        cheb_warn("CHEBFUN:blowup:deprecated",
                  "The BLOWUP() method is deprecated.\n" *
                  "Please see CHEBFUNPREF documentation for further details.")
        # But only throw it once:
        warning_off("CHEBFUN:blowup:deprecated")

        # Return previous state:
        if nargout > 0
            blowupState = _blowup_getBlowupState()
        end

        if on_off == 0
            chebfunpref_setDefaults("blowup", false)
        elseif on_off == 1
            chebfunpref_setDefaults("blowup", true)
            chebfunpref_setDefaults(["blowupPrefs", "defaultSingType"], "pole")
        elseif on_off == 2
            chebfunpref_setDefaults("blowup", true)
            chebfunpref_setDefaults(["blowupPrefs", "defaultSingType"], "sing")
        else
            cheb_error("CHEBFUN:blowup:unknownOption",
                       "Unknown blowup option: only ON, OFF, 0, 1, 2 are valid options.")
        end
    end

    # Return the previous state:
    if nargout > 0
        return blowupState
    end
    return nothing
end

function _blowup_getBlowupState()
    state = mtrue(chebfunpref().blowup) ? 1 : 0
    if state != 0
        type = chebfunpref().blowupPrefs.defaultSingType
        if _chebfun_streq(type, "sing")
            state = 2
        end
    end
    return state
end

"""
    resampling(args...)

Port of resampling.m: `resampling on` / `resampling off` are no longer
supported (throws an error); see the `refinementFunction` tech preference.
"""
resampling(varargin...) =
    cheb_error("CHEBFUN:resampling:deprecated",
               "The syntax 'resampling on' is no longer supported.\n" *
               "See the section on refinementFunction in 'help chebtech.techPref' for details.")

"""
    chebfunroot()

Port of chebfunroot.m: the root directory of the Chebfun.jl installation.
"""
chebfunroot() = normpath(joinpath(pkgdir(Chebfun1D), "..", ".."))

"""
    song = sing(str, bpm = 60)

Port of sing.m: a basic keyboard using CHEBFUNs.  `sing("STR1 STR2 ...")`
returns a ChebFun corresponding to the musical notes in each `STR`
(Helmholtz pitch notation; uppercase notes are quarter notes, lowercase
sixteenth notes; "CEG" is a chord; "+" / "-" give the octave above/below, "#"
a sharp; spaces are pauses, commas separate notes without a pause).
`sing(1)` (Ode to Joy) and `sing(2)` (God Save The Queen) are examples.
`bpm` is the tempo in beats per minute.
"""
function sing(str = nothing, bpm = nothing)
    # Set up basic frequencies.
    s0 = 2^(1 / 12)
    f0 = 440 * pi
    fp1 = 2 * f0
    fm1 = 0.5 * f0

    # Set tempo.
    if bpm === nothing
        bpm = 60
        t0 = 1 / 4
    else
        t0 = 60 / bpm / 4
    end
    q = chebfun("x", [0, t0])        # Quarter note.
    s = chebfun("x", [0, t0 / 4])    # Sixteenth note.

    notes = Dict{String,ChebFun}()
    names = ["A", "As", "B", "C", "Cs", "D", "Ds", "E", "F", "Fs", "G", "Gs"]
    keys_ = ["A", "A#", "B", "C", "C#", "D", "D#", "E", "F", "F#", "G", "G#"]
    for (oct, f00) in (("", f0), ("-", fm1), ("+", fp1))
        for (k, nm) in enumerate(keys_)
            # MATLAB: e.g. B = sin(f0*s0^2*q), As = sin(f0*s0*q), A = sin(f0*q).
            fac = k == 1 ? f00 : f00 * s0^(k - 1)
            # Quarter notes and sixteenth notes:
            Q = sin(fac * q)
            S = sin(fac * s)
            if length(nm) == 1
                notes[nm*oct] = Q
                notes[lowercase(nm)*oct] = S
            else
                # Sharps ('A#', 'a#', 'A+#', ...):
                notes[nm[1:1]*oct*"#"] = Q
                notes[lowercase(nm[1:1])*oct*"#"] = S
            end
        end
    end
    A = notes["A"]
    a = notes["a"]

    # Easy access to example tunes.
    if str === nothing || str isa Number
        if str === nothing
            str = 1
        end
        if str == 1      # Ode to Joy
            str = "BG- BG- CA DB DB CA BG- AD- G-B G-B AD- BG- BG- AD- AD-"
        elseif str == 2  # God Save The Queen
            str = "CG CG DG BG CG DG EC EC FC EC DG CG DG CG BG CG"
        end
    end
    str = collect(String(str))

    # Build the CHEBFUN from the string of notes for the tune.
    song = ChebFun()
    while !isempty(str)
        k = 0
        # Get the string for the next chord.
        for j in 1:length(str)
            k = k + 1
            if str[k] == ' ' || str[k] == ','
                break
            end
        end
        strk = str[1:k]
        str = str[k+1:end]

        # Quarter note or sixteenth note?
        if isuppercase(strk[1])
            strk = collect(uppercase(String(strk)))
            songtmp = 0 * A
        else
            strk = collect(lowercase(String(strk)))
            songtmp = 0 * a
        end

        # Assemble the chord from its constituent notes.
        j = 0
        while !isempty(strk)
            # Parse out one note from the chord.
            if length(strk) > 1 && strk[2] in ('+', '-', '#', '*')
                if length(strk) > 2 && strk[3] in ('#', '*')
                    strjk = String(strk[1:3])
                    strk = strk[4:end]
                else
                    strjk = String(strk[1:2])
                    strk = strk[3:end]
                end
            else
                strjk = String(strk[1:1])
                strk = strk[2:end]
            end

            # Set the amplitude of this note in the chord.
            j = j + 1
            amp = 0.4 / j

            # Decode and add in the note.
            if strjk == "r" || strjk == " "      # Sixteenth rest.
                songtmp = join(songtmp, 0 * s)
                break
            elseif strjk == "R"                   # Quarter rest.
                songtmp = join(songtmp, 0 * q)
                break
            else                                  # Actual note.
                note = Base.get(notes, strjk, nothing)
                if note !== nothing
                    songtmp = songtmp + amp * note
                end
            end
        end

        # Tack the chord onto the end of the song.
        song = isempty(song) ? songtmp : join(song, songtmp)
    end
    return song
end
