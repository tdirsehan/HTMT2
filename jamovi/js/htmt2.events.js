// Label an empty new group, preserving any names supplied by the researcher.
module.exports = {
    onConstructAdded(ui) {
        ui.constructs.applyToItems(0, (item, i) => {
            const label = item.controls[0];
            if (!(label.value() || '').trim())
                label.setValue('Construct ' + (i + 1));
        });
    }
};
