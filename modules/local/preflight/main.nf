/*
 * Fail the run before any work starts if a file it would publish already exists. publishDir's
 * overwrite: false would leave such a file in place silently, and registration would then record a file this run
 * didn't write.
 * main.nf doesn't call it on -resume, as a resumed run would trip over the files its own earlier attempt published.
 * A task, not a function, so that a clash stops the run with its own message, not "Unexpected error".
 * Runs natively in the Nextflow process (exec:), so it needs no container or VM.
 */
process PREFLIGHT {
    input:
    tuple val(rows), val(outputs) // the sample sheet rows, held back until checked; every URI the run would publish

    output:
    val rows

    exec:
    def existing = outputs.findAll { uri -> file(uri).exists() }
    if (existing) {
        def message = "${existing.size()} output(s) already exist, and are probably not registered in Metamist. " +
            "Register or delete them, then rerun:\n  ${existing.join('\n  ')}"
        log.error(message)
        error(message)
    }
}
